#!/bin/bash
# ============================================================================
# SLURM Utility Functions for Multi-Ancestry GWAS Pipeline
# ============================================================================
# Source this file in SLURM job scripts:
#   source /path/to/slurm_utils.sh
# ============================================================================

# The run record (rr_begin, ...; bin/run_record.sh), so every job that sources this file has it
source "$(dirname "${BASH_SOURCE[0]}")/run_record.sh"

# Where a run's analysis results go (B-05): results/, or results/<RUN_LABEL>/ for a labelled run
# (a sensitivity arm). The structure step's results/pcair and results/strata are shared by every
# label (step 0 runs once). The launcher checks RUN_LABEL and exports GWAS_RESULTS.
export GWAS_RESULTS="${GWAS_RESULTS:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/results${RUN_LABEL:+/${RUN_LABEL}}}"

# ---------------------------------------------------------------------------
# QC verdicts and gates (CP-11; bin/qc_assert.R, bin/qc_gate.sh)
# ---------------------------------------------------------------------------
# Where every step files its verdicts and sample counts. The launcher sets <run dir>/qc; a job
# submitted by hand uses <repo>/results/qc.
export GWAS_QC_DIR="${GWAS_QC_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/results/qc}"
# What each step requires from the step before it. Deliberately not read from the environment:
# QC_GATE_OVERRIDE=<id> is the only way past a gate, one named id at a time, and it is recorded.
# A new check is added to its list in the same commit that files it.
QC_REQUIRE_STRUCTURE="pcair_pc_merge,duplicates_removed"
# adapter_null_converged and adapter_hapcount_sum added 30 Nov 2026 (the null fit's convergence; every
# sample's hapcounts summing to 2 over the modelled ancestries)
# adapter_relatedness added 1 Dec 2026 (decision GW-11): how the task handled relatives; for a survival trait
# with SURVIVAL_RELATEDNESS=auto or unrelated (or a binary trait with BINARY_RELATEDNESS=auto or unrelated, 2 Dec
# 2026), FAIL when step 1a's decision or its analysis's unrelated set is missing, was chosen for another subset, or an
# analysed pair is related
# adapter_study_term added 1 Dec 2026: the survival traits' study term (COX_STUDY_TERM), the study groups and their
# merges; FAIL when a merge was needed and could not be made (no STUDY_PERIODS, or a study group without a row)
QC_REQUIRE_GWAS="adapter_stratum_check,adapter_sample_join,adapter_grm_cover,adapter_model_n,adapter_null_converged,adapter_hapcount_sum,adapter_relatedness,adapter_study_term"
# What a survival GWAS task with SURVIVAL_RELATEDNESS=auto or unrelated (and a binary one with BINARY_RELATEDNESS=auto
# or unrelated, 2 Dec 2026) also requires: the unrelated-set step's verdict (step 1a, bin/unrelated_set.R: every
# analysis's kept list holds no pair above SURVIVAL_KIN_THRESH)
QC_REQUIRE_UNRELATED="unrelated_set"
# MultiSuSiE (STEP 2c, slurm/submit_multisusie.sh; 15 Dec 2026): the plan job's own verdicts before it submits the
# windows (each stratum's samples, N, events and varY from its null model; the windows), and, at the end of the merge job,
# those and every window's convergence (bin/run_multisusie.py) and the merge's
QC_REQUIRE_MULTISUSIE_PLAN="multisusie_inputs,multisusie_windows"
QC_REQUIRE_MULTISUSIE="multisusie_inputs,multisusie_windows,multisusie_converged,multisusie_merge"
# qc_gate_or_exit REQUIRED_IDS LABEL: stop this job (exit 3) unless every id is there and passed
qc_gate_or_exit() {
    "$(dirname "${BASH_SOURCE[0]}")/qc_gate.sh" --require "$1" --dir "${GWAS_QC_DIR}" && return 0
    echo "ERROR: the QC gate before $2 stopped this job (QC GATE lines above; ${GWAS_QC_DIR}). QC_GATE_OVERRIDE=<id> proceeds on purpose and is recorded." >&2
    exit 3
}

# Check if running under SLURM
is_slurm_job() {
    [[ -n "${SLURM_JOB_ID:-}" ]]
}

# Get array task info
get_array_info() {
    if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
        echo "SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID}"
        echo "SLURM_ARRAY_TASK_COUNT=${SLURM_ARRAY_TASK_COUNT:-1}"
        echo "SLURM_ARRAY_TASK_MIN=${SLURM_ARRAY_TASK_MIN:-0}"
        echo "SLURM_ARRAY_TASK_MAX=${SLURM_ARRAY_TASK_MAX:-0}"
    fi
}

# Get item from array based on SLURM task ID
# Usage: item=$(get_array_item "EUR,AAC,LAT1,LAT2,OTHER")
get_array_item() {
    local items="$1"
    local delimiter="${2:-,}"

    if [[ -z "${SLURM_ARRAY_TASK_ID:-}" ]]; then
        echo "ERROR: Not running as SLURM array job" >&2
        return 1
    fi

    # Convert to array
    IFS="$delimiter" read -ra arr <<< "$items"

    # Get item (0-indexed adjustment if needed)
    local idx=$((SLURM_ARRAY_TASK_ID))
    if [[ $idx -ge ${#arr[@]} ]]; then
        echo "ERROR: Array index $idx out of range (max: $((${#arr[@]}-1)))" >&2
        return 1
    fi

    echo "${arr[$idx]}"
}

# Print SLURM job info
print_slurm_info() {
    echo "=============================================="
    echo "SLURM Job Information"
    echo "=============================================="
    echo "Job ID:        ${SLURM_JOB_ID:-N/A}"
    echo "Job Name:      ${SLURM_JOB_NAME:-N/A}"
    echo "Partition:     ${SLURM_JOB_PARTITION:-N/A}"
    echo "Node:          ${SLURMD_NODENAME:-N/A}"
    echo "CPUs:          ${SLURM_CPUS_PER_TASK:-N/A}"
    echo "Memory:        ${SLURM_MEM_PER_NODE:-N/A} MB"
    echo "Array Task ID: ${SLURM_ARRAY_TASK_ID:-N/A}"
    echo "Working Dir:   $(pwd)"
    echo "=============================================="
}

# Set thread counts for common tools
set_thread_env() {
    local threads="${SLURM_CPUS_PER_TASK:-4}"

    export OMP_NUM_THREADS=$threads
    export MKL_NUM_THREADS=$threads
    export OPENBLAS_NUM_THREADS=$threads
    export NUMEXPR_NUM_THREADS=$threads
    export VECLIB_MAXIMUM_THREADS=$threads

    # R
    export R_THREADS=$threads
    export MC_CORES=$threads

    # PLINK
    export PLINK_THREADS=$threads

    echo "Set thread count to $threads for parallel operations"
}

# single_threaded_math_libs WORKERS: one BLAS / OpenMP thread per process, for a job whose program
# forks WORKERS workers itself (the Tractor-GENESIS adapter forks --threads = SLURM_CPUS_PER_TASK
# of them). set_thread_env gives BLAS SLURM_CPUS_PER_TASK threads; in each of 16 forked workers that is
# 16 x 16 threads on 16 cores (30 Nov 2026). MC_CORES stays the worker count. Must run before the
# program starts: OpenBLAS / MKL read these when the library loads.
single_threaded_math_libs() {
    local workers="${1:-1}" v
    for v in OMP_NUM_THREADS OPENMP_NUM_THREADS MKL_NUM_THREADS OPENBLAS_NUM_THREADS GOTO_NUM_THREADS \
             BLIS_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS; do
        export "$v=1"
    done
    echo "BLAS / OpenMP: 1 thread per process (${workers} forked worker(s) share the ${SLURM_CPUS_PER_TASK:-?} CPUs)"
}

# Memory-aware chunk processing
# Usage: process_with_memory_limit <total_items> <mem_per_item_mb>
calculate_chunk_size() {
    local total_items=$1
    local mem_per_item_mb=${2:-100}

    local available_mem_mb=${SLURM_MEM_PER_NODE:-16000}
    local max_items=$((available_mem_mb / mem_per_item_mb))

    # Leave some headroom
    max_items=$((max_items * 8 / 10))

    if [[ $max_items -gt $total_items ]]; then
        echo $total_items
    else
        echo $max_items
    fi
}

# Check if we should run this stratum based on sample size
# Usage: should_run_stratum "EUR" 150 30
should_run_stratum() {
    local stratum="$1"
    local n_samples="$2"
    local min_n="${3:-30}"

    if [[ $n_samples -ge $min_n ]]; then
        return 0  # Yes, run it
    else
        echo "Stratum $stratum has N=$n_samples < min_n=$min_n, skipping" >&2
        return 1  # No, skip it
    fi
}

# Survival columns, one pair per trait. The handoff contract names them <trait>_time and
# <trait>_event (efs_time/efs_event, os_time/os_event: docs/HANDOFF_CONTRACT.md); TIME_COL_<trait>
# and EVENT_COL_<trait> (e.g. TIME_COL_efs) override one trait's names. There is no setting that
# applies to every trait at once.
trait_time_col()  { local v="TIME_COL_$1";  printf '%s' "${!v:-$(gs_value "$v" || printf '%s' "$1_time")}"; }
trait_event_col() { local v="EVENT_COL_$1"; printf '%s' "${!v:-$(gs_value "$v" || printf '%s' "$1_event")}"; }
# Is a trait time-to-event? (SURVIVAL_TRAITS, comma-separated)
# default_covariates: the model's covariates when COVARIATES is not set. The study's list,
# HANDOFF_DIR/phenotypes/covariates.txt (one column name per line; docs/HANDOFF_CONTRACT.md), then
# the first N_PCS_MODEL PCs the structure step writes (within-stratum PCs for a stratum, cohort PCs
# for POOLED). Fails, naming the file, if the list is missing.
default_covariates() {
    local f="${HANDOFF_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/handoff}/phenotypes/covariates.txt" names k
    [[ -s "$f" ]] || { echo "ERROR: COVARIATES is not set and ${f} (the study's covariate list) is missing" >&2; return 1; }
    names="$(tr -d '\r' < "$f" | awk 'NF {print $1}' | paste -sd, -)"
    k="${N_PCS_MODEL:-$(rr_default N_PCS_MODEL)}"
    printf '%s%s%s' "$names" "${names:+,}" "$(seq -f 'PC%g' 1 "$k" | paste -sd, -)"
}

# bundle_strata: the strata of the handoff bundle (HANDOFF_DIR/ancestry/strata.tsv), comma-joined,
# sorted; the default STRATA_LIST (CP-22). Fails, naming the file, if it is missing.
bundle_strata() {
    local f="${HANDOFF_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/handoff}/ancestry/strata.tsv"
    [[ -s "$f" ]] || { echo "ERROR: ${f} (the bundle's strata) is missing or empty" >&2; return 1; }
    awk -F'\t' 'NR > 1 && $2 != "" {print $2}' "$f" | sort -u | paste -sd, -
}

# bundle_lai_method: which caller made the bundle's local ancestry, from its manifest's '# lai_method' line
# (9 Dec 2026): rfmix2 (RFMix v2, the default since then: local_ancestry/rfmix2/chr<N>.msp.tsv) or flare
# (local_ancestry/flare/chr<N>.anc.vcf.gz + flare_index_map.tsv). Read exactly as bin/check_handoff_bundle.sh reads it:
#   '# lai_method' rfmix2|flare          -> that caller (the contract);
#   no '# lai_method', '# local_ancestry' -> the harmonization branch's interim key (rfmix2, flare or rfmix2,flare):
#                                            rfmix2 when it names rfmix2 (the default), else flare;
#   neither line                          -> flare (a bundle made before 9 Dec 2026), unless local_ancestry/rfmix2/
#                                            exists, which is refused: such a bundle is RFMix v2's and lacks the line.
# Fails, naming the value and the fix, on anything else, and when the manifest is missing.
bundle_lai_method() {
    local h="${HANDOFF_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/handoff}" m v old
    m="${h}/manifest.tsv"
    [[ -s "$m" ]] || { echo "ERROR: ${m} (the bundle's manifest, which says its lai_method) is missing or empty" >&2; return 1; }
    v="$(awk -F'\t' '$1 == "# lai_method" {print $2; exit}' "$m")"
    old="$(awk -F'\t' '$1 == "# local_ancestry" {print $2; exit}' "$m")"
    if [[ -n "$v" ]]; then
        case "$v" in
            rfmix2|flare) ;;
            *) echo "ERROR: ${m}: '# lai_method' is '${v}', not rfmix2 or flare. It names the ONE caller whose local ancestry the bundle carries; re-make the manifest upstream with make_handoff_manifest.sh --lai-method rfmix2 (the default) or --lai-method flare" >&2; return 1 ;;
        esac
        if [[ -n "$old" && ",${old}," != *",${v},"* ]]; then
            echo "ERROR: ${m}: '# lai_method ${v}' disagrees with '# local_ancestry ${old}'; re-make the manifest upstream so that the two agree (or drop the '# local_ancestry' line)" >&2; return 1
        fi
        echo "$v"
    elif [[ -n "$old" ]]; then
        case "$old" in
            rfmix2|rfmix2,flare|flare,rfmix2) echo rfmix2 ;;
            flare) echo flare ;;
            *) echo "ERROR: ${m}: no '# lai_method' line, and '# local_ancestry' is '${old}', not rfmix2, flare or rfmix2,flare; add the header line '# lai_method<TAB>rfmix2' (or flare) to the manifest" >&2; return 1 ;;
        esac
    elif [[ -d "${h}/local_ancestry/rfmix2" ]]; then
        echo "ERROR: ${m} has no '# lai_method' line, so the bundle would be read as a FLARE bundle (made before 9 Dec 2026), but ${h}/local_ancestry/rfmix2/ exists: re-make the manifest upstream with make_handoff_manifest.sh --lai-method rfmix2, which writes the header line '# lai_method<TAB>rfmix2'" >&2; return 1
    else
        echo flare
    fi
}

# bundle_lai_index_map: the bundle's ancestry numbering as "anc_index<TAB>label" rows (with that header), for
# either method: flare -> local_ancestry/flare_index_map.tsv as it is; rfmix2 -> the code line of
# local_ancestry/rfmix2/chr<first chromosome>.msp.tsv, '#Subpopulation order/codes: AFR=0<TAB>AMR=1 ...', read
# here in awk as bin/la_rfmix2_msp.py codes reads it (codes 0..K-1, labels unique). The check of the bundle
# (bin/check_handoff_bundle.sh) has made sure every chromosome's msp carries the same code line.
bundle_lai_index_map() {
    local h="${HANDOFF_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/handoff}" method f
    method="$(bundle_lai_method)" || return 1
    if [[ "$method" == flare ]]; then
        f="${h}/local_ancestry/flare_index_map.tsv"
        [[ -s "$f" ]] || { echo "ERROR: ${f} is missing (lai_method flare)" >&2; return 1; }
        cat "$f"
    else
        local fs=("${h}"/local_ancestry/rfmix2/chr*.msp.tsv)
        [[ -e "${fs[0]}" ]] || { echo "ERROR: no ${h}/local_ancestry/rfmix2/chr<N>.msp.tsv (lai_method rfmix2)" >&2; return 1; }
        f="$(printf '%s\n' "${fs[@]}" | sort -V | head -1)"
        awk -v f="$f" 'NR == 1 {
            if (sub(/^#Subpopulation order\/codes:[ \t]*/, "") == 0) { print "ERROR: " f ": line 1 is not RFMix v2'"'"'s #Subpopulation order/codes: line" > "/dev/stderr"; bad = 1; exit 1 }
            k = split($0, t, /[ \t]+/)
            for (i = 1; i <= k; i++) {
                if (t[i] == "") continue
                if (split(t[i], kv, "=") != 2 || kv[2] !~ /^[0-9]+$/ || (kv[2] in lab) || (kv[1] in seen)) {
                    print "ERROR: " f ": line 1 entry " t[i] " is not a unique LABEL=code" > "/dev/stderr"; bad = 1; exit 1 }
                lab[kv[2]] = kv[1]; seen[kv[1]] = 1; n++ }
            exit }
            END { if (bad) exit 1
                  if (n == 0) { print "ERROR: " f ": line 1 names no ancestry" > "/dev/stderr"; exit 1 }
                  for (c = 0; c < n; c++) if (!(c in lab)) { print "ERROR: " f ": line 1 codes are not 0.." n - 1 > "/dev/stderr"; exit 1 }
                  print "anc_index\tlabel"; for (c = 0; c < n; c++) print c "\t" lab[c] }' "$f"
    fi
}

# The owner's sample exclusions (EXCLUDE_SAMPLES, 2 Dec 2026; docs/WORKFLOW.md section 10, "Step 0").
# exclusion_rows FILE: one line per listed sample, "ID<TAB>reason<TAB>line number", in file order. The first word of a
# line is the ID, the rest (after a tab or a space) its reason; '#' lines and blank lines are skipped; a first line whose
# first word is sample_id or IID is a header. bin/qc_assert.R (read_sample_exclusions) reads the file the same way.
# Fails (status 1, the reason on stderr, without the file's name: the caller says which file) when the file cannot be
# read or names an ID twice.
exclusion_rows() {
    [[ -f "$1" && -r "$1" ]] || { echo "does not exist or cannot be read" >&2; return 1; }
    awk '{ sub(/\r$/, "") }
         /^[ \t]*(#|$)/ { next }
         { l = $0; sub(/^[ \t]+/, "", l); id = l; sub(/[ \t].*$/, "", id); rest = ""
           if (match(l, /[ \t]/)) { rest = substr(l, RSTART + 1); gsub(/\t/, " ", rest); gsub(/^ +| +$/, "", rest) }
           if (!n_lines++ && (id == "sample_id" || id == "IID")) next
           if (id in at) { printf "line %d: sample %s is listed twice (also line %d)\n", NR, id, at[id] > "/dev/stderr"; bad = 1; exit }
           at[id] = NR; row[++n] = id "\t" rest "\t" NR }
         END { if (bad) exit 1; for (i = 1; i <= n; i++) print row[i] }' "$1"     # rows only when the whole list reads
}
# exclusion_ids_md5 FILE: md5 of the listed IDs, sorted and unique, one per line: the digest the GWAS writes in its
# '## sample_exclusion=' line (bin/qc_assert.R, exclusion_ids_md5), so STEP 2b can tell which list a table was made with
exclusion_ids_md5() {
    local rows; rows="$(exclusion_rows "$1")" || return 1
    { [[ -z "$rows" ]] || cut -f1 <<< "$rows"; } | LC_ALL=C sort -u | md5sum | cut -d' ' -f1
}
# exclusion_file: the list a job applies: the launch's copy in its run record (GWAS_EXCLUDE_FILE, which the launcher
# checked against the cohort and froze), else EXCLUDE_SAMPLES (a job submitted by hand; relative: from the repo root);
# nothing when no exclusion is set
exclusion_file() {
    if [[ -n "${GWAS_EXCLUDE_FILE:-}" ]]; then printf '%s' "${GWAS_EXCLUDE_FILE}"; return 0; fi
    local f="${EXCLUDE_SAMPLES-$(rr_default EXCLUDE_SAMPLES)}"
    [[ -z "$f" || "$f" == /* ]] || f="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/${f}"
    printf '%s' "$f"
}

trait_is_survival() { [[ ",${SURVIVAL_TRAITS-$(rr_default SURVIVAL_TRAITS)}," == *",$1,"* ]]; }
trait_is_quantitative() { [[ ",${QUANTITATIVE_TRAITS-$(rr_default QUANTITATIVE_TRAITS)}," == *",$1,"* ]]; }

# Print a command so it can be read, and pasted back into a shell: plain words as they are,
# anything with spaces or special characters quoted. Used by the DRY_RUN modes.
print_cmd() {
    local a out=""
    for a in "$@"; do
        if [[ "$a" =~ ^[A-Za-z0-9_./:=,%@+-]+$ ]]; then out+=" $a"; else out+=" $(printf '%q' "$a")"; fi
    done
    echo "${out# }"
}

# Ancestry labels for one stratum's Tractor decomposition (the adapter's --ancestries), read
# from data/tractor/<stratum>/ancestries.txt: one label per line, as in the handoff bundle's
# local_ancestry/ancestry_labels.txt (commas also accepted; blank lines and # comments ignored).
# Prints the labels comma-separated. Fails, naming the file, if it is missing or lists nothing,
# or if a label is malformed or repeated. There is no default list on purpose.
# Usage: anc="$(read_stratum_ancestries data/tractor/EUR/ancestries.txt)" || exit 1
read_stratum_ancestries() {
    local file="$1" labels bad dup
    if [[ ! -f "$file" ]]; then
        echo "ERROR: ${file} does not exist; every stratum needs its ancestries.txt (docs/HANDOFF_CONTRACT.md)" >&2
        return 1
    fi
    labels="$(awk '{ sub(/#.*/, ""); gsub(/\r/, ""); n = split($0, a, /[ \t,]+/)
                     for (i = 1; i <= n; i++) if (a[i] != "") print a[i] }' "$file")"
    if [[ -z "$labels" ]]; then
        echo "ERROR: ${file} lists no ancestry" >&2
        return 1
    fi
    bad="$(awk '!/^[A-Za-z][A-Za-z0-9_]*$/ { print; exit }' <<< "$labels")"
    if [[ -n "$bad" ]]; then
        echo "ERROR: ${file}: '${bad}' is not an ancestry label" >&2
        return 1
    fi
    dup="$(awk 'seen[$0]++ { print; exit }' <<< "$labels")"
    if [[ -n "$dup" ]]; then
        echo "ERROR: ${file} lists ${dup} twice" >&2
        return 1
    fi
    paste -sd, - <<< "$labels"
}

# GWAS types to run
GWAS_TYPES="tractor_la,standard,ancestry_specific"

# PRS methods
PRS_METHODS="prs_csx,gaudi,disco_divas,sdpr_admix,mussel,prosper"

# QTL types
QTL_TYPES="eqtl,sqtl,pqtl,mqtl,caqtl,hqtl"

# Export for use in other scripts. There is no cohort-wide ancestry list here (each stratum's comes
# from its own ancestries.txt, read_stratum_ancestries above) and no trait list: traits come only
# from the launcher's switch table (bin/run_record.sh); the stale list that was here is gone.
export GWAS_TYPES PRS_METHODS QTL_TYPES
