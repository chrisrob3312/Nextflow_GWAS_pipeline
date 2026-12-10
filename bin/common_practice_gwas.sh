#!/usr/bin/env bash
# ============================================================================
# common_practice_gwas.sh: the COMMON-PRACTICE association engine, one stratum x one trait (10 Dec 2026)
# ============================================================================
# The comparator of the owner's 2 x 2 design (docs/COMMON_PRACTICE_2X2.md): harmonization {naive merge-first, ours}
# x engine {common practice, ours}. Within one GrafAnc stratum it runs what a typical multi-ancestry GWAS does:
#   1. the stratum's genotyped samples with every column the model needs (complete cases; bin/common_practice.R prepare)
#   2. LD-pruned common SNPs (plink2 --maf CP_PRUNE_MAF --indep-pairwise 50 5 0.2) of those samples
#   3. time-to-event only: one of each pair above --king_cutoff removed (plink2 --king-cutoff; SPACox assumes
#      unrelated people); binary / quantitative keep everyone, SAIGE's GRM models the relatives
#   4. PCs within the stratum (plink2 --pca --n_pcs on the pruned SNPs), added to the covariates
#   5. binary / quantitative: SAIGE step 1 (step1_fitNULLGLMM.R, the null GLMM with the GRM from the pruned SNPs, LOCO)
#      and step 2 per chromosome (step2_SPAtests.R, SPA tests; Firth for binary from p < 0.01);
#      time-to-event: SPACox per chromosome (bin/run_spacox.R)
#   6. the tools' raw output saved first (<out_dir>/<stratum>/raw/), then turned into the standard table
#      <out_dir>/<stratum>.sumstats.gz (docs/SUMSTATS_SCHEMA.md, --assoc_model standard columns; bin/common_practice.R convert)
# The meta-analysis across strata is bin/meta_analyze_strata.R --method fixed --se_source model (METAL's STDERR scheme;
# slurm/submit_common_practice.sh meta, or the Nextflow COMMON_PRACTICE_META process).
#
#   common_practice_gwas.sh --bfile PREFIX --pheno FILE --trait T --model binary|quantitative|survival
#       --stratum S [--strata_file FILE] --covariates sex,age_at_diagnosis --n_pcs 5 --out_dir DIR
#       [--time_col C --event_col C --time_origin diagnosis|eoi --eoi_col C] [--chroms "1 2 ... 22"]
#       [--min_mac 20] [--king_cutoff 0.0884] [--min_stratum_n 50] [--valid_mac_min 20] [--valid_events_min 1]
#       [--dosage_vcf TEMPLATE_with_{chr}] [--threads N]
# --bfile is the PLINK 1 hard-call set every step reads (pruning, PCs, the GRM, the genotype counts); with --dosage_vcf
# the association tests read the dosages (FORMAT/DS) of that per-chromosome VCF instead.
# Tools: plink2 (PLINK2=...), Rscript, and SAIGE's step1_fitNULLGLMM.R / step2_SPAtests.R (on PATH, or SAIGE_STEP1 /
# SAIGE_STEP2) or the R package SPACox. A missing tool stops the run before anything is computed, naming it.
# A stratum with fewer than --min_stratum_n analysable samples: run_counts.tsv says skipped_below_min_stratum_n, no table,
# exit 0 (as our engine).
# ============================================================================
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
die() { echo "ERROR: common_practice: $*" >&2; exit 1; }

BFILE=""; PHENO=""; TRAIT=""; MODEL=""; STRATUM=""; STRATA_FILE=""; COVS=""; NPCS=""; OUT=""
TIME_COL=""; EVENT_COL=""; TIME_ORIGIN=diagnosis; EOI_COL=eoi_day; CHROMS="$(seq -s ' ' 1 22)"
MIN_MAC=20; KING=0.0884; MIN_N=50; VMAC=20; VEV=1; DOSAGE_VCF=""; THREADS=1
PRUNE_MAF="${CP_PRUNE_MAF:-0.01}"; PRUNE="50 5 0.2"
while [[ $# -gt 0 ]]; do
    [[ $# -ge 2 ]] || die "option $1 has no value"
    case "$1" in
        --bfile) BFILE="$2" ;; --pheno) PHENO="$2" ;; --trait) TRAIT="$2" ;; --model) MODEL="$2" ;;
        --stratum) STRATUM="$2" ;; --strata_file) STRATA_FILE="$2" ;; --covariates) COVS="$2" ;; --n_pcs) NPCS="$2" ;;
        --out_dir) OUT="$2" ;; --time_col) TIME_COL="$2" ;; --event_col) EVENT_COL="$2" ;; --time_origin) TIME_ORIGIN="$2" ;;
        --eoi_col) EOI_COL="$2" ;; --chroms) CHROMS="${2//,/ }" ;; --min_mac) MIN_MAC="$2" ;; --king_cutoff) KING="$2" ;;
        --min_stratum_n) MIN_N="$2" ;; --valid_mac_min) VMAC="$2" ;; --valid_events_min) VEV="$2" ;;
        --dosage_vcf) DOSAGE_VCF="$2" ;; --threads) THREADS="$2" ;;
        *) die "unknown option $1" ;;
    esac
    shift 2
done
for v in BFILE PHENO TRAIT MODEL STRATUM NPCS OUT; do [[ -n "${!v}" ]] || die "--$(tr 'A-Z' 'a-z' <<< "$v" | sed 's/^npcs$/n_pcs/;s/^out$/out_dir/') is required"; done
case "$MODEL" in binary|quantitative|survival) ;; *) die "--model must be binary, quantitative or survival (got '${MODEL}')" ;; esac
[[ "$MODEL" != survival || ( -n "$TIME_COL" && -n "$EVENT_COL" ) ]] || die "a survival trait needs --time_col and --event_col"
[[ "$NPCS" =~ ^[0-9]+$ ]] || die "--n_pcs must be a whole number"
# --chroms: numbers, ranges (1-22) or both, separated by commas or spaces
_cx=""; for t in $CHROMS; do if [[ "$t" =~ ^([0-9]+)-([0-9]+)$ ]]; then _cx+=" $(seq -s ' ' "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}")"; else _cx+=" ${t#chr}"; fi; done
CHROMS="${_cx# }"

# ---- the tools, before anything runs
PLINK2="${PLINK2:-plink2}"; RSCRIPT="${RSCRIPT:-Rscript}"
command -v "$PLINK2" >/dev/null 2>&1 || die "plink2 is not installed: '${PLINK2}' is not on PATH (set PLINK2=/path/to/plink2). Nothing was run."
command -v "$RSCRIPT" >/dev/null 2>&1 || die "Rscript is not on PATH (set RSCRIPT=...). Nothing was run."
if [[ "$MODEL" == survival ]]; then
    "$RSCRIPT" -e 'quit(status = !requireNamespace("SPACox", quietly = TRUE))' >/dev/null 2>&1 \
        || die "SPACox is not installed: the R package SPACox (the common-practice time-to-event test; remotes::install_github('WenjianBI/SPACox')) is not found by ${RSCRIPT}. Nothing was run."
    TOOL=spacox
else
    S1="${SAIGE_STEP1:-$(command -v step1_fitNULLGLMM.R 2>/dev/null || true)}"
    S2="${SAIGE_STEP2:-$(command -v step2_SPAtests.R 2>/dev/null || true)}"
    [[ -n "$S1" && -f "$S1" ]] || die "SAIGE is not installed: step1_fitNULLGLMM.R is not on PATH and SAIGE_STEP1 is not set (SAIGE 1.x, e.g. the wzhou88/saige:1.3.0 image, gives it). Nothing was run."
    [[ -n "$S2" && -f "$S2" ]] || die "SAIGE is not installed: step2_SPAtests.R is not on PATH and SAIGE_STEP2 is not set. Nothing was run."
    TOOL=saige
fi
for e in bed bim fam; do [[ -s "${BFILE}.${e}" ]] || die "--bfile ${BFILE}: ${BFILE}.${e} is missing or empty"; done
[[ -s "$PHENO" ]] || die "--pheno ${PHENO} is missing or empty"
[[ -z "$STRATA_FILE" || -s "$STRATA_FILE" ]] || die "--strata_file ${STRATA_FILE} is missing or empty"
if [[ -n "$DOSAGE_VCF" ]]; then
    for c in $CHROMS; do f="${DOSAGE_VCF//\{chr\}/$c}"; [[ -s "$f" ]] || die "--dosage_vcf: ${f} (chromosome ${c}) is missing"; done
fi

SD="${OUT}/${STRATUM}"; RAW="${SD}/raw"; WK="${SD}/work"; SS="${OUT}/${STRATUM}.sumstats.gz"; RC="${SD}/run_counts.tsv"
mkdir -p "$RAW" "$WK"; rm -f "$SS" "$RC"
plink() { "$PLINK2" --threads "$THREADS" "$@" >/dev/null || die "plink2 failed: plink2 $*  (log: the --out prefix .log)"; }
counts() { printf 'key\tvalue\n' > "$RC"; while [[ $# -gt 1 ]]; do printf '%s\t%s\n' "$1" "$2" >> "$RC"; shift 2; done; }
echo "common_practice: ${TRAIT} (${MODEL}) in ${STRATUM}: ${TOOL}; covariates ${COVS:-none} + PC1..PC${NPCS} within the stratum"

# 1. samples
"$RSCRIPT" "${HERE}/common_practice.R" prepare --pheno "$PHENO" --fam "${BFILE}.fam" --trait "$TRAIT" --model "$MODEL" \
    --time_col "${TIME_COL:-none}" --event_col "${EVENT_COL:-none}" --time_origin "$TIME_ORIGIN" --eoi_col "$EOI_COL" \
    --covariates "$COVS" ${STRATA_FILE:+--strata_file "$STRATA_FILE"} --stratum "$STRATUM" --out_prefix "${WK}/s" \
    || die "preparing the samples of ${STRATUM} failed"
N0="$(wc -l < "${WK}/s.keep")"
if (( N0 < MIN_N )); then
    counts status skipped_below_min_stratum_n stratum "$STRATUM" n_analysable "$N0" min_stratum_n "$MIN_N" tool "$TOOL"
    echo "common_practice: ${STRATUM}: ${N0} analysable sample(s), below --min_stratum_n ${MIN_N}: skipped (no table)"
    exit 0
fi

# 2. LD-pruned common SNPs of these samples (the GRM, the PCs, the relatedness)
plink --bfile "$BFILE" --keep "${WK}/s.keep" --maf "$PRUNE_MAF" --snps-only just-acgt --indep-pairwise $PRUNE --out "${WK}/prune"
[[ -s "${WK}/prune.prune.in" ]] || die "no SNP left after LD pruning at MAF >= ${PRUNE_MAF} in ${STRATUM}"

# 3. relatives (time-to-event): one of each pair above the cutoff out
REL="SAIGE GLMM with the GRM of the LD-pruned SNPs: relatives kept"
N_REL=""
if [[ "$MODEL" == survival ]]; then
    plink --bfile "$BFILE" --keep "${WK}/s.keep" --extract "${WK}/prune.prune.in" --king-cutoff "$KING" --out "${RAW}/king"
    awk 'NR == FNR { if (FNR > 1 || $1 !~ /^#/) k[$NF] = 1; next } ($2 in k)' "${RAW}/king.king.cutoff.in.id" "${WK}/s.keep" > "${WK}/keep.tmp"
    N_REL=$(( N0 - $(wc -l < "${WK}/keep.tmp") ))
    mv "${WK}/keep.tmp" "${WK}/s.keep"
    awk 'NR == FNR { k[$2] = 1; next } ($2 in k)' "${WK}/s.keep" "${WK}/s.events.keep" > "${WK}/ev.tmp" && mv "${WK}/ev.tmp" "${WK}/s.events.keep"
    REL="plink2 --king-cutoff ${KING} on the LD-pruned SNPs: ${N_REL} of ${N0} removed before SPACox (unrelated samples)"
fi
N1="$(wc -l < "${WK}/s.keep")"
(( N1 > NPCS + 1 )) || die "${STRATUM}: ${N1} sample(s) left, too few for ${NPCS} PCs"

# 4. PCs within the stratum, on the samples left (relatives removed); the phenotype file kept to the same samples
awk -F'\t' 'NR == FNR { k[$2] = 1; next } FNR == 1 || ($1 in k)' "${WK}/s.keep" "${WK}/s.pheno.tsv" > "${WK}/sp.tmp" && mv "${WK}/sp.tmp" "${WK}/s.pheno.tsv"
plink --bfile "$BFILE" --keep "${WK}/s.keep" --extract "${WK}/prune.prune.in" --make-bed --out "${WK}/grm"
PCLIST=""
if (( NPCS > 0 )); then
    plink --bfile "${WK}/grm" --pca "$NPCS" --out "${RAW}/pca"
    "$RSCRIPT" "${HERE}/common_practice.R" add_pcs --pheno "${WK}/s.pheno.tsv" --eigenvec "${RAW}/pca.eigenvec" --n_pcs "$NPCS" --out "${WK}/tool.pheno.tsv" \
        || die "adding the PCs failed"
    PCLIST="$(seq -s, -f 'PC%g' 1 "$NPCS")"
else
    cp "${WK}/s.pheno.tsv" "${WK}/tool.pheno.tsv"
fi
ALLCOV="${COVS}${COVS:+${PCLIST:+,}}${PCLIST}"
NEV=NA; [[ "$MODEL" != quantitative ]] && NEV="$(wc -l < "${WK}/s.events.keep")"

# genotype counts on the analysed samples (N, MAC, EAF, carriers; events / cases among the carriers)
plink --bfile "$BFILE" --keep "${WK}/s.keep" --geno-counts --out "${WK}/counts"
CE=""
if [[ "$MODEL" != quantitative ]]; then
    if [[ -s "${WK}/s.events.keep" ]]; then plink --bfile "$BFILE" --keep "${WK}/s.events.keep" --geno-counts --out "${WK}/counts_events"
    else awk -F'\t' 'NR == 1' "${WK}/counts.gcount" > "${WK}/counts_events.gcount"; fi
    CE="${WK}/counts_events.gcount"
fi

# chromosome codes as the .bim writes them (SAIGE's --chrom must match the file)
BIMCHR="$(awk 'NR == 1 { print ($1 ~ /^chr/) ? "chr" : "" }' "${BFILE}.bim")"
RAWS=(); ORIENTS=(); TESTED_CHROMS=()
for c in $CHROMS; do
    awk -v c="${BIMCHR}${c}" '$1 == c { f = 1; exit } END { exit !f }' "${BFILE}.bim" || continue
    TESTED_CHROMS+=("$c")
done
(( ${#TESTED_CHROMS[@]} > 0 )) || die "no variant of ${BFILE}.bim on the chromosomes ${CHROMS}"

if [[ "$TOOL" == saige ]]; then
    TT=binary; [[ "$MODEL" == quantitative ]] && TT=quantitative
    "$RSCRIPT" "$S1" --plinkFile="${WK}/grm" --phenoFile="${WK}/tool.pheno.tsv" --phenoCol="$TRAIT" \
        ${ALLCOV:+--covarColList="$ALLCOV"} --sampleIDColinphenoFile=IID --traitType="$TT" \
        --outputPrefix="${RAW}/saige_step1" --nThreads="$THREADS" --LOCO=TRUE --IsOverwriteVarianceRatioFile=TRUE \
        > "${RAW}/saige_step1.log" 2>&1 || { tail -20 "${RAW}/saige_step1.log" >&2; die "SAIGE step 1 failed (${RAW}/saige_step1.log)"; }
    for f in rda varianceRatio.txt; do [[ -s "${RAW}/saige_step1.${f}" ]] || die "SAIGE step 1 wrote no ${RAW}/saige_step1.${f}"; done
    for c in "${TESTED_CHROMS[@]}"; do
        if [[ -n "$DOSAGE_VCF" ]]; then
            v="${DOSAGE_VCF//\{chr\}/$c}"; idx="${v}.csi"; [[ -f "$idx" ]] || idx="${v}.tbi"
            GIN=(--vcfFile="$v" --vcfFileIndex="$idx" --vcfField=DS --chrom="chr${c#chr}")
        else
            GIN=(--bedFile="${BFILE}.bed" --bimFile="${BFILE}.bim" --famFile="${BFILE}.fam" --AlleleOrder=alt-first --chrom="${BIMCHR}${c}")
        fi
        FIRTH=(); [[ "$TT" == binary ]] && FIRTH=(--is_Firth_beta=TRUE --pCutoffforFirth=0.01)
        "$RSCRIPT" "$S2" "${GIN[@]}" --SAIGEOutputFile="${RAW}/saige_step2.chr${c}.txt" --minMAC="$MIN_MAC" \
            --GMMATmodelFile="${RAW}/saige_step1.rda" --varianceRatioFile="${RAW}/saige_step1.varianceRatio.txt" \
            --LOCO=TRUE --is_output_moreDetails=TRUE "${FIRTH[@]}" \
            > "${RAW}/saige_step2.chr${c}.log" 2>&1 || { tail -20 "${RAW}/saige_step2.chr${c}.log" >&2; die "SAIGE step 2 failed on chr${c} (${RAW}/saige_step2.chr${c}.log)"; }
        [[ -s "${RAW}/saige_step2.chr${c}.txt" ]] || die "SAIGE step 2 wrote no ${RAW}/saige_step2.chr${c}.txt"
        RAWS+=("${RAW}/saige_step2.chr${c}.txt")
    done
    VER="SAIGE $("$RSCRIPT" -e 'cat(tryCatch(as.character(packageVersion("SAIGE")), error = function(e) "version unknown (package not loadable here)"))' 2>/dev/null) (${S1##*/}, ${S2##*/})"
    PSRC="SAIGE p.value (saddlepoint; Firth BETA for binary traits from p < 0.01); P_TOTAL_NORMAL = p.value.NA"
else
    for c in "${TESTED_CHROMS[@]}"; do
        GIN=(--bfile "$BFILE"); [[ -n "$DOSAGE_VCF" ]] && GIN=(--vcf "${DOSAGE_VCF//\{chr\}/$c}")
        "$RSCRIPT" "${HERE}/run_spacox.R" --pheno "${WK}/tool.pheno.tsv" --time_col "$TIME_COL" --event_col "$EVENT_COL" \
            --covariates "$ALLCOV" --keep "${WK}/s.keep" --chrom "${BIMCHR}${c}" "${GIN[@]}" --min_mac "$MIN_MAC" \
            --threads "$THREADS" --out_prefix "${RAW}/spacox.chr${c}" > "${RAW}/spacox.chr${c}.log" 2>&1 \
            || { tail -20 "${RAW}/spacox.chr${c}.log" >&2; die "SPACox failed on chr${c} (${RAW}/spacox.chr${c}.log)"; }
        RAWS+=("${RAW}/spacox.chr${c}.raw.tsv"); ORIENTS+=("${RAW}/spacox.chr${c}.orient.tsv")
    done
    VER="SPACox $("$RSCRIPT" -e 'cat(as.character(packageVersion("SPACox")))' 2>/dev/null)"
    PSRC="SPACox p.value.spa (saddlepoint); P_TOTAL_NORMAL = p.value.norm; BETA = Stat / Var, SE = 1 / sqrt(Var) (one-step score estimate)"
fi

# 6. the standard table (the raw output above stays as written)
ORI=""; (( ${#ORIENTS[@]} )) && ORI="$(IFS=,; echo "${ORIENTS[*]}")"
"$RSCRIPT" "${HERE}/common_practice.R" convert --tool "$TOOL" --raw "$(IFS=,; echo "${RAWS[*]}")" ${ORI:+--orient "$ORI"} \
    --counts "${WK}/counts.gcount" ${CE:+--counts_events "$CE"} --stratum "$STRATUM" --model "$MODEL" --n_events "$NEV" \
    --valid_mac_min "$VMAC" --valid_events_min "$VEV" \
    --meta "engine=common_practice" --meta "tool=${VER}" --meta "trait=${TRAIT}" --meta "covariates=${ALLCOV}" \
    --meta "pcs=plink2 --pca ${NPCS} within the stratum on LD-pruned SNPs (MAF >= ${PRUNE_MAF}, --indep-pairwise ${PRUNE})" \
    --meta "relatedness=${REL}" --meta "p_source=${PSRC}" --meta "min_mac=${MIN_MAC}" \
    --meta "genotypes=$([[ -n "$DOSAGE_VCF" ]] && echo "dosages (FORMAT/DS) of ${DOSAGE_VCF}" || echo "hard calls of ${BFILE}")" \
    --meta "samples=${N1} analysed (${N0} complete cases in the stratum${N_REL:+, ${N_REL} related removed}); events/cases ${NEV}" \
    --output "$SS" || die "converting the ${TOOL} output failed (the raw output is kept in ${RAW})"
NT="$(zcat "$SS" | awk '!/^##/' | tail -n +2 | wc -l)"
counts status ok stratum "$STRATUM" tool "$TOOL" n_analysable "$N0" n_related_removed "${N_REL:-NA}" n_null "$N1" n_events "$NEV" n_tested "$NT"
echo "common_practice: ${STRATUM}: ${NT} variant(s) -> ${SS}; raw tool output in ${RAW}"
