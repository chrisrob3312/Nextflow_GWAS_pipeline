#!/usr/bin/env bash
# ============================================================================
# test_chassis.sh: local checks for the SLURM / bash chassis
# ============================================================================
# Covers every done-when of CP-01, M-04, CP-02, CP-03, CP-28 and B-03 that can be checked
# without a cluster. No Slurm and no conda needed: fake sbatch, sacct and conda (tests/fakes/)
# go first on PATH, and the conda envs are empty directories with stub programs in them.
# The behavioural checks run on a copy of the repo in a temporary directory, so nothing is
# written into this checkout. Light and sequential: no R analysis runs.
#
#   tests/test_chassis.sh [work_dir]        exit 0 only if every check passed
# ============================================================================
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${HERE}/.." && pwd)"
W="${1:-$(mktemp -d)}"; mkdir -p "$W"; W="$(cd "$W" && pwd)"
pass=0; failn=0
# Under pipefail, `producer | grep -q` can fail at random: grep -q exits at the first match and the
# producer, if still writing, dies of SIGPIPE. Multi-line checks below match against "$(producer)".
ok()      { echo "  ok   $1"; pass=$((pass + 1)); }
bad()     { echo "  FAIL $1"; failn=$((failn + 1)); }
check()   { local name="$1"; shift; if "$@" >/dev/null 2>&1; then ok "$name"; else bad "$name"; fi; }
section() { echo ""; echo "== $*"; }
has()     { grep -qF -- "$2" <<< "$1"; }     # has "$output" "literal text"

# --- a clean environment: nothing from the caller's shell may change a result
for v in SLURM_PARTITION SLURM_ACCOUNT SLURM_TMPDIR SLURM_JOB_ID SLURM_ARRAY_JOB_ID SLURM_ARRAY_TASK_ID \
         SLURM_CPUS_PER_TASK SLURM_SUBMIT_DIR GWAS_REPO GWAS_RUN_ID GWAS_RUN_DIR GWAS_ENV LOG_DIR DRY_RUN \
         GWAS_CONDA_MODULE CONDA_PREFIX SBATCH_PARTITION SBATCH_ACCOUNT STRATUM_MIN_N PC_SCALE MRMEGA_PCS BUNDLE_RULES; do
    unset "$v"
done
while IFS='|' read -r name _; do unset "$name"; done < <(bash -c "source '${REPO}/bin/run_record.sh'; printf '%s\n' \"\${RR_SWITCHES[@]}\"")
unset -f conda 2>/dev/null

# --- the copy of the repo, fixtures, fakes
C="${W}/repo"
rm -rf "${C:?}" "${W:?}/slurm" "${W:?}/envs" "${W:?}/scratch"; mkdir -p "$C"
tar -C "$REPO" --exclude=./.git --exclude=./results --exclude=./logs --exclude=./data --exclude=./work -cf - . | tar -C "$C" -xf -
REAL_RSCRIPT="$(command -v Rscript || true)"     # before the fakes go on PATH
REAL_BCFTOOLS="$(command -v bcftools || true)"   # the lai stub hands real work to it (the RFMix v2 site restriction)
REAL_PYTHON3="$(command -v python3 || true)"      # the gwas-py stub hands real work to it
export FAKE_SLURM_DIR="${W}/slurm"; mkdir -p "$FAKE_SLURM_DIR"
export PATH="${C}/tests/fakes:${PATH}"
export GWAS_ENVS_DIR="${W}/envs" GWAS_SCRATCH="${W}/scratch"
mkdir -p "${W}/envs/"{gwas-r,gwas-py,lai,mrmega}/bin "${W}/scratch"
# Stub Rscript inside the gwas-r env: emulates bin/check_r_libs.R (packages in FAKE_R_MISSING are
# missing), and stands in for every analysis script (prints its arguments, exits FAKE_RSCRIPT_EXIT).
cat > "${W}/envs/gwas-r/bin/Rscript" <<EOF
#!/usr/bin/env bash
# Scripts that need only base R + data.table run in the real R (when there is one)
case "\${1:-}" in */ingest_structure.R|*/qc_assert.R|*/meta_analyze_strata.R|*/create_qq_plot.R|*/unrelated_set.R) [[ -n "${REAL_RSCRIPT}" ]] && exec "${REAL_RSCRIPT}" "\$@" ;; esac
EOF
cat >> "${W}/envs/gwas-r/bin/Rscript" <<'EOF'
if [[ "${1:-}" == */check_r_libs.R ]]; then
    shift; bad=0
    for p in "$@"; do
        if [[ " ${FAKE_R_MISSING:-} " == *" $p "* ]]; then echo "MISSING $(printf '%-12s' "$p") there is no package called '$p'"; bad=1
        else echo "ok      $(printf '%-12s' "$p") 0.0"; fi
    done
    exit "$bad"
fi
echo "stub Rscript: $*"
# As bin/create_qq_plot.R when there is no real R (with one, the real script runs, above)
if [[ "${1:-}" == */create_qq_plot.R ]]; then
    prev=""; for a in "$@"; do [[ "$prev" == --output-prefix ]] && qo="$a"; [[ "$prev" == --p-col ]] && qp="$a"; prev="$a"; done
    printf 'p_col\tlambda_gc\tn_p\n%s\t1\t1\n' "${qp:-P}" > "${qo}.lambda.tsv"
fi
# As the adapter: write <output_prefix>.run_counts.tsv (status from FAKE_ADAPTER_STATUS)
if [[ "${1:-}" == */tractor_genesis_adapter.R ]]; then
    prev=""; for a in "$@"; do [[ "$prev" == --output_prefix ]] && out="$a"; prev="$a"; done
    st="${FAKE_ADAPTER_STATUS:-ok}"
    sp=""; for a in "$@"; do [[ "$sp" == --stratum && ",${FAKE_SKIP_STRATUM:-}," == *",$a,"* ]] && st=skipped_below_min_stratum_n; sp="$a"; done
    if [[ "$st" == ok ]]; then nt=900; else nt=NA; fi
    printf 'key\tvalue\nstatus\t%s\nstratum\tEUR\nstratum_check\tpassed\nmin_stratum_n\t50\nn_null\t%s\nn_variants\t1000\nn_pass_mac\t950\nn_tested\t%s\nn_failed\t2\n' \
        "$st" "${FAKE_N_NULL:-120}" "$nt" > "${out}.run_counts.tsv"
    # and, when it ran, a genomic-order table with its "## covariates=" line (FAKE_META_CHR<n> replaces
    # that line for chromosome n; FAKE_TOTAL=1 adds the total-dose columns BETA_TOTAL / SE_TOTAL / P_TOTAL)
    nout=0; sp=""; for a in "$@"; do [[ "$sp" == --stratum && ",${FAKE_NO_OUTPUT:-}," == *",$a,"* ]] && nout=1; sp="$a"; done
    if [[ "$st" == ok && $nout == 0 ]]; then
        cov=""; chr=""; prev=""; for a in "$@"; do [[ "$prev" == --covariates ]] && cov="$a"; [[ "$prev" == --chromosome ]] && chr="$a"; prev="$a"; done
        mv="FAKE_META_CHR${chr}"
        th=""; tv=""; [[ "${FAKE_TOTAL:-0}" == 1 ]] && { th=$'\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL'; tv=$'\t0.1\t0.05\t0.04'; }
        # FAKE_LEADS=1 (SP-3): a survival table with the validity flags; chr1 a testable lead (P_TOTAL, P_JOINT 1e-9),
        # chr2 an untestable one (P_TOTAL 1e-8, P_JOINT 1e-9, TESTABLE_TOTAL / TESTABLE_JOINT 0)
        pj=0.5; ml=""
        if [[ "${FAKE_LEADS:-0}" == 1 ]]; then
            ml=$'\n## model=survival'; th=$'\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\tTESTABLE_TOTAL\tTESTABLE_JOINT'
            case "$chr" in 1) pj=1e-9; tv=$'\t0.1\t0.05\t1e-9\t1\t1' ;; 2) pj=1e-9; tv=$'\t0.1\t0.05\t1e-8\t0\t0' ;; *) tv=$'\t0.1\t0.05\t0.04\t1\t1' ;; esac
        fi
        printf '%s%s\nCHR\tPOS\tID\tREF\tALT\tN\tP_JOINT\tMAC_EUR\tBETA_EUR\tSE_EUR\tP_EUR%s\n%s\t100\t%s:100\tA\tG\t120\t%s\t30\t0.1\t0.05\t0.04%s\n' \
            "${!mv:-## covariates=${cov}}" "$ml" "$th" "$chr" "$chr" "$pj" "$tv" | gzip > "${out}.tractor_genesis.genomic_order.tsv.gz"
    fi
    # with --study_term (a survival task, COX_STUDY_TERM; 1 Dec 2026): the study tables the adapter writes next to its results
    stt=""; sn=""; ch=""; prev=""; for a in "$@"; do [[ "$prev" == --study_term ]] && stt="$a"; [[ "$prev" == --stratum ]] && sn="$a"; [[ "$prev" == --chromosome ]] && ch="$a"; prev="$a"; done
    if [[ "$st" == ok && -n "$stt" && "$stt" != none ]]; then
        printf 'STRATUM\tTRAIT\tSTUDY_TERM\tstudy_group\tn\tevents\tenrol_start\tenrol_end\tgroup\tgroup_n\tgroup_events\n%s\tstub\t%s\tREDIAL\t3\t1\t2009\t2014\tSJ_TXV+REDIAL\t9\t12\n' "$sn" "$stt" > "${out}.study_groups.tsv"
        printf 'STRATUM\tTRAIT\tstep\tmerged\tinto\n%s\tstub\t1\tREDIAL\tSJ_TXV\n' "$sn" > "${out}.study_merges.tsv"
        printf '## stratum=%s\n## selection=stub\n## columns=stub\nSTRATUM\tID\tP_TOTAL_STUDY_STRATA\n%s\t%s:100\t0.5\n' "$sn" "$sn" "$ch" > "${out}.study_term_sensitivity.tsv"
    fi
    # and its QC verdicts (bin/qc_assert.R): PASS, INFO for the model when skipped, FAIL for the id
    # named in FAKE_ADAPTER_QC_FAIL
    mkdir -p "${GWAS_QC_DIR}/assertions.d"
    for id in adapter_stratum_check adapter_sample_join adapter_grm_cover adapter_model_n adapter_null_converged adapter_hapcount_sum adapter_relatedness adapter_study_term; do
        v=PASS; [[ "$id" == adapter_model_n && "$st" != ok ]] && v=INFO; [[ "$id" == "${FAKE_ADAPTER_QC_FAIL:-}" ]] && v=FAIL
        printf '%s\t%s\t%s\tstub adapter %s\n' "$id" "$v" "${FAKE_N_NULL:-120}" "$out" > "${GWAS_QC_DIR}/assertions.d/${id}.stub.$$.tsv"
    done
fi
# As the unrelated-set step (step 1a) without a real R: an empty kept list and its verdict
if [[ "${1:-}" == */unrelated_set.R ]]; then
    prev=""; for a in "$@"; do [[ "$prev" == --out_prefix ]] && uo="$a"; prev="$a"; done
    mkdir -p "$(dirname "${uo}")"; : > "${uo}.kept.txt"
    mkdir -p "${GWAS_QC_DIR}/assertions.d"
    printf 'unrelated_set\tPASS\t0\tstub unrelated set\n' > "${GWAS_QC_DIR}/assertions.d/unrelated_set.stub.$$.tsv"
fi
# As the structure step without a real R: file its verdict
if [[ "${1:-}" == */ingest_structure.R || "${1:-}" == */genesis_pcair_pcrelate.R ]]; then
    mkdir -p "${GWAS_QC_DIR}/assertions.d"
    printf 'pcair_pc_merge\t%s\t8\tstub structure step\n' "${FAKE_PC_MERGE:-PASS}" > "${GWAS_QC_DIR}/assertions.d/pcair_pc_merge.stub.$$.tsv"
    printf 'duplicates_removed\tPASS\t0\tstub structure step\n' > "${GWAS_QC_DIR}/assertions.d/duplicates_removed.stub.$$.tsv"
fi
exit "${FAKE_RSCRIPT_EXIT:-0}"
EOF
# Stub python3 inside the gwas-py env: emulates bin/check_envs.sh's import check (modules in FAKE_PY_MISSING are
# missing; numba and MultiSuSiE are not on this machine's python3) and hands every other call to the real python3.
cat > "${W}/envs/gwas-py/bin/python3" <<EOF
#!/usr/bin/env bash
if [[ "\${1:-}" == -c && "\${2:-}" == *importlib.import_module* ]]; then
    shift 2; bad=0
    for m in "\$@"; do
        if [[ " \${FAKE_PY_MISSING:-} " == *" \$m "* ]]; then echo "MISSING \$(printf '%-12s' "\$m") No module named '\$m'"; bad=1
        else echo "ok      \$(printf '%-12s' "\$m") 0.0 (stub)"; fi
    done
    echo "python 3.13 (stub) at \$0"
    exit "\$bad"
fi
[[ -n "${REAL_PYTHON3}" ]] && exec "${REAL_PYTHON3}" "\$@"
echo "python3 (gwas-py stub): no real python3 on this machine for: \$*" >&2; exit 1
EOF
chmod +x "${W}/envs/gwas-py/bin/python3"
printf '#!/bin/sh\necho "openjdk version \\"21.0.10\\" (stub)" >&2\n' > "${W}/envs/lai/bin/java"
# stub MR-MEGA: with -o <root>, writes <root>.result (a header and one row) as MR-MEGA does
cat > "${W}/envs/mrmega/bin/MR-MEGA" <<'EOF'
#!/bin/sh
echo "MR-MEGA (stub) $*"
o=""; while [ $# -gt 0 ]; do [ "$1" = "-o" ] && o="$2"; shift; done
[ -n "$o" ] && printf 'MarkerName\tChromosome\tPosition\tEA\tNEA\tNcohort\tP-value_association\n1:1:A:G\t1\t1\tG\tA\t3\t0.5\n' > "$o.result"
exit 0
EOF
for e in gwas-r lai; do printf '#!/bin/sh\necho "bcftools 1.25 (stub)"\necho "Using htslib 1.25"\n' > "${W}/envs/${e}/bin/bcftools"; done
# the lai stub answers --version itself and hands anything else (the RFMix v2 extraction's site restriction) to the
# real bcftools when there is one; without one it fails, saying so
{ printf '#!/bin/sh\n'
  printf 'case "${1:-}" in --version|-v|"") echo "bcftools 1.25 (stub)"; echo "Using htslib 1.25"; exit 0 ;; esac\n'
  printf '[ -n "%s" ] && exec "%s" "$@"\n' "${REAL_BCFTOOLS}" "${REAL_BCFTOOLS}"
  printf 'echo "bcftools (lai stub): no real bcftools on this machine for: $*" >&2; exit 1\n'; } > "${W}/envs/lai/bin/bcftools"
cp "${C}/tests/toy/fake_extract_tracts.py" "${W}/envs/lai/bin/extract_tracts.py"   # Tractor's RFMix v2 script, stood in for
chmod +x "${W}/envs/lai/bin/extract_tracts.py"
cp "${C}/tests/toy/fake_extract_tracts_flare.py" "${W}/envs/lai/bin/extract_tracts_flare.py"   # Tractor's script, stood in for
chmod +x "${W}/envs/gwas-r/bin/Rscript" "${W}/envs/lai/bin/java" "${W}/envs/mrmega/bin/MR-MEGA" "${W}"/envs/*/bin/bcftools "${W}/envs/lai/bin/extract_tracts_flare.py"
STRATA_DEFAULT=(EUR AAC LAT1 LAT2 OTHER)
for s in "${STRATA_DEFAULT[@]}"; do mkdir -p "${C}/data/tractor/${s}"; done
printf 'EUR\n' > "${C}/data/tractor/EUR/ancestries.txt"
printf 'AFR\nEUR\n' > "${C}/data/tractor/AAC/ancestries.txt"
for s in LAT1 LAT2 OTHER; do printf 'AFR\nAMR\nEUR\n' > "${C}/data/tractor/${s}/ancestries.txt"; done
printf 'AFR\nAMR\nEUR\n' > "${C}/data/tractor/ancestries.txt"       # cohort-wide list (GxG pooled, PRS)
# the stub bundle's strata (ancestry/strata.tsv: EUR AFR AMR MIX), the launcher's default STRATA_LIST
for s in AFR AMR MIX; do mkdir -p "${C}/data/tractor/${s}"; done
printf 'AFR\nEUR\n' > "${C}/data/tractor/AFR/ancestries.txt"
for s in AMR MIX; do printf 'AFR\nAMR\nEUR\n' > "${C}/data/tractor/${s}/ancestries.txt"; done
# the handoff bundle (HANDOFF_DIR default <repo>/data/handoff): the stub the checker's tests use
bash "${C}/scripts/test/make_stub_bundle.sh" "${C}/data/handoff" >/dev/null 2>&1 || echo "  (make_stub_bundle.sh failed)"
L="${C}/slurm/submit_full_pipeline.sh"
G="${C}/slurm/submit_gwas_array.sh"
SITE=(SLURM_PARTITION=testpart SLURM_ACCOUNT=testacct)
# Since 11 Dec 2026 (owner decision D1) this study's settings declare no binary trait: trait.mrd = binary and the arms
# binary_grm / binary_unrelated are commented out. The checks whose purpose is the binary model's wiring through the
# launcher read SB instead: this study's settings with those three lines declared again, as a study with a binary trait
# would have them (TRAITS_LIST then defaults to mrd,mrd_level,efs,os, as before D1).
SB="${W}/settings_binary_mrd.txt"
sed -e 's/^# trait\.mrd       = binary /trait.mrd       = binary /' -e 's/^# arm\.binary_grm = /arm.binary_grm = /' \
    -e 's/^# arm\.binary_unrelated = /arm.binary_unrelated = /' "${C}/config/gwas_settings.txt" > "$SB"

echo "work dir: ${W}"

# ============================================================================
section "syntax: bash -n on every chassis script"
for f in "$REPO"/slurm/*.sh "$REPO"/bin/*.sh "$REPO"/shell/*.sh "$REPO"/tests/*.sh "$REPO"/tests/fakes/*; do
    check "bash -n ${f#"$REPO"/}" bash -n "$f"
done
if command -v shellcheck >/dev/null 2>&1; then
    for f in "$REPO"/slurm/*.sh "$REPO"/bin/*.sh; do check "shellcheck ${f#"$REPO"/}" shellcheck -S error "$f"; done
else
    echo "  (shellcheck is not installed: skipped)"
fi

# ============================================================================
section "CP-02 / CP-28 greps (on this checkout)"
out="$(grep -rn 'partition=normal\|--output=logs/' "$REPO/slurm/")"
[[ -z "$out" ]] && ok "grep partition=normal / --output=logs/ in slurm/: nothing" || bad "grep found: $out"
out="$(grep -n ANCESTRIES "$REPO/bin/slurm_utils.sh")"
[[ -z "$out" ]] && ok "grep ANCESTRIES bin/slurm_utils.sh: nothing" || bad "grep found: $out"

section "CP-01: every Rscript/python3 call is preceded by a source of bin/activate_env.sh"
# Within each file, and within each heredoc job, the activate_env.sh line must come before every
# non-comment line calling Rscript or python3.
out="$(cd "$REPO" && grep -rln 'Rscript\|python3' slurm/ bin/slurm_utils.sh | while read -r f; do
    awk -v f="$f" '
        /<<.?EOF/ { act = 0 }                                   # a heredoc job starts afresh
        /activate_env\.sh/ && !/^[[:space:]]*#/ { act = 1 }
        /Rscript|python3/ && !/^[[:space:]]*#/ && !/activate_env/ { n++; if (!act) print f ":" FNR ": " $0 }
        END { if (n == 0) print f ": no call found?" }' "$f"; done)"
[[ -z "$out" ]] && ok "every call has an activate_env.sh source before it" || bad "not preceded: ${out}"
n_calls="$(cd "$REPO" && grep -rn 'Rscript\|python3' slurm/ bin/slurm_utils.sh | grep -cv '^[^:]*:[0-9]*:[[:space:]]*#')"
echo "       (${n_calls} lines checked)"

section "CP-01: envs.tsv and the env specs"
check "envs.tsv: four envs" test "$(tail -n +2 "$REPO/envs.tsv" | wc -l)" -eq 4
check "envs.tsv: yml_sha256 matches envs/*.yml (bin/envs_tsv.sh --check)" bash "$REPO/bin/envs_tsv.sh" --check
for e in gwas-r gwas-py lai mrmega; do check "envs/${e}.yml exists, prefix uses \${GWAS_ENVS_DIR}" grep -qP "^${e}\t\\\$\{GWAS_ENVS_DIR\}/${e}\t" "$REPO/envs.tsv"; done
for p in r-base bioconductor-genesis bioconductor-seqarray bioconductor-seqvartools bioconductor-snprelate \
         bioconductor-gwastools r-coxme r-survival r-metafor r-data.table r-optparse r-argparse r-qqman r-ggplot2 r-matrix r-r.utils \
         r-coloc r-susier r-grab bcftools; do
    grep -q "^  - ${p}[=<>]" "$REPO/envs/gwas-r.yml" || bad "gwas-r.yml lacks ${p}"
done
ok "gwas-r.yml lists the 15 planned packages + r-r.utils, r-coloc, r-susier, r-grab (SPAGRM, 2 Dec 2026), bcftools"
grep -q '^  - r-grab=0.2.5 ' "$REPO/envs/gwas-r.yml" && grep -q '^  - r-matrix=1.7_5 ' "$REPO/envs/gwas-r.yml" && grep -q '^  - bcftools=1.24 ' "$REPO/envs/gwas-r.yml" \
    && ok "gwas-r.yml: r-grab 0.2.5; r-matrix 1.7_5 (lme4 pins Matrix exactly) and bcftools 1.24 (gsl 2.7), the pins with which the env solves (2 Dec 2026)" || bad "gwas-r.yml pins"
check "lai.yml has bcftools (the extraction step's site restriction)" grep -q "^  - bcftools=" "$REPO/envs/lai.yml"

# ============================================================================
section "CP-01 / M-04: bin/activate_env.sh (fake conda)"
AE="${C}/bin/activate_env.sh"
out="$(bash -c 'set -eu; source "$1" gwas-py >/dev/null; echo "opts=$- prefix=$CONDA_PREFIX env=$GWAS_ENV sha=$GWAS_ENV_YML_SHA256 tmp=$TMPDIR"' _ "$AE" 2>&1)"
has "$out" "prefix=${W}/envs/gwas-py" && ok "activates the prefix from envs.tsv" || bad "activation: $out"
[[ "$out" == *"opts="*e*u* ]] && ok "caller's set -e and set -u are back on afterwards" || bad "options after: $out"
has "$out" "sha=$(awk -F'\t' '$1 == "gwas-py" {print $3}' "$REPO/envs.tsv")" && ok "exports GWAS_ENV_YML_SHA256 from envs.tsv" || bad "sha: $out"
has "$out" "tmp=${W}/scratch/tmp" && ok "TMPDIR = \$GWAS_SCRATCH/tmp when the site sets no SLURM_TMPDIR" || bad "TMPDIR: $out"
out="$(bash -c 'source "$1" gwas-py >/dev/null; echo "opts=$-"' _ "$AE" 2>&1)"
[[ "$out" != *e* && "$out" != *u* ]] && ok "caller without set -e/-u stays without them" || bad "options leaked: $out"
mkdir -p "${W}/nodetmp"
out="$(SLURM_TMPDIR="${W}/nodetmp" bash -c 'source "$1" gwas-py >/dev/null; echo "tmp=$TMPDIR"' _ "$AE" 2>&1)"
has "$out" "tmp=${W}/nodetmp" && ok "TMPDIR = \$SLURM_TMPDIR when the site sets it" || bad "SLURM_TMPDIR: $out"
if [[ "$(stat -f -c %T /dev/shm 2>/dev/null)" == tmpfs ]]; then
    out="$(env -u GWAS_SCRATCH TMPDIR=/dev/shm bash -c 'source "$1" gwas-py; echo "rc=$?"' _ "$AE" 2>&1)"
    has "$out" "rc=1" && has "$out" "/dev/shm is tmpfs" && ok "refuses a TMPDIR on tmpfs, saying so" || bad "tmpfs: $out"
fi
mv "${W}/envs/lai" "${W}/envs/lai.away"
out="$(bash -c 'source "$1" lai; echo "rc=$? caller continues"' _ "$AE" 2>&1)"
has "$out" "env 'lai'" && has "$out" "${W}/envs/lai does not exist" && ok "missing prefix: names the env and the path" || bad "missing prefix: $out"
has "$out" "rc=1 caller continues" && ok "missing prefix: returns 1, does not exit the caller's shell" || bad "return: $out"
out="$(bash -c 'set -e; source "$1" lai; echo SHOULD-NOT-PRINT' _ "$AE" 2>&1)"; rc=$?
[[ $rc -ne 0 && "$out" != *SHOULD-NOT-PRINT* ]] && ok "under set -e the job stops at the failed activation" || bad "set -e: rc=$rc $out"
mv "${W}/envs/lai.away" "${W}/envs/lai"
out="$(bash "$AE" gwas-r 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "must be sourced" && ok "refuses to be run instead of sourced" || bad "run directly: rc=$rc $out"
out="$(env -u GWAS_ENVS_DIR bash -c 'source "$1" gwas-r' _ "$AE" 2>&1)"
has "$out" "GWAS_ENVS_DIR is not set" && ok "names GWAS_ENVS_DIR when it is needed and unset" || bad "GWAS_ENVS_DIR: $out"

# 16 Dec 2026: is the env at the prefix the one envs.tsv records? The env build job leaves .gwas_env_build.tsv (after a
# build that passed its check) and .gwas_env_rebuild_failed.tsv (in an old env that a failed rebuild put back).
PYSHA="$(awk -F'\t' '$1 == "gwas-py" {print $3}' "$REPO/envs.tsv")"; OLDSHA="$(printf '%064d' 7)"
BREC="${W}/envs/gwas-py/.gwas_env_build.tsv"; BFAIL="${W}/envs/gwas-py/.gwas_env_rebuild_failed.tsv"
ae_state() { bash -c 'source "$1" gwas-py; echo "rc=$? state=$GWAS_ENV_BUILD_STATE sha=$GWAS_ENV_YML_SHA256"' _ "$AE" 2>&1; }
out="$(ae_state)"
has "$out" "rc=0 state=unrecorded sha=${PYSHA}" && ! has "$out" "WARNING" && ok "env without a build record: unrecorded, no warning, sha from envs.tsv" || bad "unrecorded: $out"
printf 'env\tgwas-py\nyml_sha256\t%s\njob\t101\ndate\t2026-12-16\n' "$PYSHA" > "$BREC"
out="$(ae_state)"
has "$out" "rc=0 state=current sha=${PYSHA}" && ! has "$out" "WARNING" && has "$out" "activate_env: gwas-py (yml sha256 ${PYSHA:0:12})" \
    && ok "build record with the sha256 of envs.tsv: current" || bad "current: $out"
printf 'env\tgwas-py\nyml_sha256\t%s\njob\t90\ndate\t2026-12-01\n' "$OLDSHA" > "$BREC"
out="$(ae_state)"
has "$out" "rc=0 state=stale sha=${OLDSHA}" && has "$out" "WARNING env 'gwas-py'" && has "$out" "is NOT the env envs.tsv records" \
    && has "$out" "activate_env: gwas-py (NOT CURRENT: built from yml sha256 ${OLDSHA:0:12}, envs.tsv records ${PYSHA:0:12})" \
    && ok "built from another yml than envs.tsv records: stale, WARNING, the run record gets the sha256 it was built from" || bad "stale by sha: $out"
rm -f "$BREC"
printf 'env\tgwas-py\nwanted_yml_sha256\t%s\njob\t102\ndate\t2026-12-17\nreason\tmicromamba exit 1: logs/build_env_gwas-py.log\n' "$PYSHA" > "$BFAIL"
out="$(ae_state)"
has "$out" "rc=0 state=stale sha=unknown" && has "$out" "the last rebuild failed (job 102, 2026-12-17: micromamba exit 1: logs/build_env_gwas-py.log)" \
    && has "$out" "this is the env from before" && has "$out" "NOT CURRENT: built from yml sha256 unknown" \
    && ok "a failed rebuild put the old env back: it still activates (rc 0), stale, WARNING with job and reason, sha256 unknown (not the new yml's)" || bad "failed rebuild: $out"
out="$(bash -c 'set -eu; source "$1" gwas-py >/dev/null 2>&1; echo "still-running prefix=$CONDA_PREFIX"' _ "$AE" 2>&1)"
has "$out" "still-running prefix=${W}/envs/gwas-py" && ok "a stale env does not stop a job under set -e (the old env runs what it ran before)" || bad "stale under set -e: $out"

section "CP-01: bin/check_envs.sh (stub programs in the fake envs)"
out="$(bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "STALE   build record the last rebuild failed (job 102" && has "$out" "HARD FAIL: gwas-py is not the env envs.tsv records" \
    && has "$out" "check_envs: FAIL (gwas-py)" && grep -q "^ok      MultiSuSiE" <<< "$out" \
    && ok "check_envs fails an env a failed rebuild left as before (STALE), even when every import answers" || bad "stale env passed check_envs: rc=$rc $(tail -4 <<< "$out")"
rm -f "$BFAIL"
printf 'env\tgwas-py\nyml_sha256\t%s\njob\t103\ndate\t2026-12-17\n' "$PYSHA" > "$BREC"
out="$(bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "ok      build record built from envs/gwas-py.yml sha256 ${PYSHA:0:12}" && [[ "$(grep -c '^note    build record no build record' <<< "$out")" -eq 3 ]] \
    && ok "check_envs: a current build record is reported; the three envs without one are noted, not failed" || bad "build record lines: rc=$rc $(grep 'build record' <<< "$out")"
rm -f "$BREC"
out="$(bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "check_envs: PASS" && ok "all present: exit 0, PASS" || bad "all present: rc=$rc $(tail -3 <<< "$out")"
# Tractor's extraction scripts (placed by hand) are reported; a missing one is a WARNING, not a failure: the launcher
# refuses a RUN_TRACTOR_PREP launch that needs it
mv "${W}/envs/lai/bin/extract_tracts.py" "${W}/envs/lai/extract_tracts.py.away"
out="$(bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
mv "${W}/envs/lai/extract_tracts.py.away" "${W}/envs/lai/bin/extract_tracts.py"
[[ $rc -eq 0 ]] && has "$out" "check_envs: PASS" && has "$out" "WARNING: Tractor's extract_tracts.py is not in the lai env" && has "$out" "lai_method rfmix2 (the default) needs it" \
    && grep -q "^ok      extract_tracts_flare.py ${W}/envs/lai/bin/extract_tracts_flare.py" <<< "$out" \
    && ok "lai env without Tractor's extract_tracts.py: reported (WARNING naming the rfmix2 default), still PASS" || bad "extractor report: rc=$rc $(grep -i 'extract' <<< "$out")"
out="$(FAKE_R_MISSING="coxme metafor" bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && ok "coxme and metafor missing: non-zero exit" || bad "coxme/metafor missing: rc=$rc"
has "$out" "HARD FAIL: coxme" && has "$out" "HARD FAIL: metafor" && ok "coxme and metafor named as hard failures" || bad "messages: $out"
out="$(FAKE_R_MISSING="GRAB" bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "MISSING GRAB" && has "$out" "HARD FAIL: GRAB is missing; SURVIVAL_RELATEDNESS=spagrm (ARM=survival_spagrm) stops without it" \
    && ok "GRAB missing (SPAGRM, 2 Dec 2026): fails, named as a hard failure" || bad "GRAB missing: rc=$rc $(grep -i grab <<< "$out")"
out="$(FAKE_R_MISSING="qqman" bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "check_envs: FAIL (gwas-r)" && ok "any other missing R package also fails" || bad "qqman: rc=$rc"
out="$(FAKE_R_MISSING="hyprcoloc" bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "note    hyprcoloc    not installed" && ok "hyprcoloc missing: noted, not a failure (installed by hand, RUN_COLOC only)" || bad "hyprcoloc note: rc=$rc"
out="$(FAKE_R_MISSING="coloc" bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "MISSING coloc" && ok "coloc missing: fails" || bad "coloc missing: rc=$rc"
out="$(FAKE_PY_MISSING="MultiSuSiE" bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "MISSING MultiSuSiE" && has "$out" "check_envs: FAIL (gwas-py)" \
    && ok "MultiSuSiE missing from gwas-py: fails (bin/run_multisusie.py needs it)" || bad "MultiSuSiE missing: rc=$rc $(tail -3 <<< "$out")"
out="$(FAKE_PY_MISSING="numba" bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "MISSING numba" && has "$out" "check_envs: FAIL (gwas-py)" && ok "numba missing from gwas-py: fails" || bad "numba missing: rc=$rc"
mv "${W}/envs/lai/bin/bcftools" "${W}/bcftools.away"
out="$(bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "MISSING bcftools" && has "$out" "check_envs: FAIL (lai)" && ok "bcftools missing from lai: fails (a copy elsewhere on PATH does not count)" || bad "bcftools lai: rc=$rc $(tail -2 <<< "$out")"
mv "${W}/bcftools.away" "${W}/envs/lai/bin/bcftools"
mv "${W}/envs/mrmega/bin/MR-MEGA" "${W}/MR-MEGA.away"
out="$(bash "${C}/bin/check_envs.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "MISSING MR-MEGA" && ok "MR-MEGA not on PATH in mrmega: fails" || bad "MR-MEGA: rc=$rc"
mv "${W}/MR-MEGA.away" "${W}/envs/mrmega/bin/MR-MEGA"
if command -v Rscript >/dev/null 2>&1; then
    out="$(Rscript "${C}/bin/check_r_libs.R" utils NoSuchPackageXYZ 2>&1)"; rc=$?
    [[ $rc -eq 1 ]] && has "$out" "ok      utils" && has "$out" "MISSING NoSuchPackageXYZ" \
        && ok "bin/check_r_libs.R with real R: reports ok / MISSING, exits 1" || bad "check_r_libs.R: rc=$rc $out"
fi

section "M-04: bin/test_job_env.sh (small generated .gz, real R)"
if command -v Rscript >/dev/null 2>&1 && Rscript -e 'quit(status = !all(sapply(c("data.table", "R.utils"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    mv "${W}/envs/gwas-r/bin/Rscript" "${W}/Rscript.stub"            # use the real R for this one
    out="$(SLURM_JOB_ID=7 SLURM_ARRAY_TASK_ID=1 SLURM_CPUS_PER_TASK=2 TEST_GZ_BYTES=2e5 bash "${C}/bin/test_job_env.sh" 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "test_job_env: PASS" && has "$out" "R sees SLURM_ARRAY_TASK_ID=1" && has "$out" "is inside TMPDIR ${W}/scratch/tmp" \
        && ok "prints the three SLURM variables from bash and R; fread decompresses inside TMPDIR" || bad "test_job_env: rc=$rc $(tail -5 <<< "$out")"
    out="$(SLURM_JOB_ID=7 SLURM_CPUS_PER_TASK=2 TEST_GZ_BYTES=2e5 bash "${C}/bin/test_job_env.sh" 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "FAIL  SLURM_ARRAY_TASK_ID is empty" && ok "an empty SLURM_ARRAY_TASK_ID fails the test" || bad "empty var: rc=$rc"
    mv "${W}/Rscript.stub" "${W}/envs/gwas-r/bin/Rscript"
else
    echo "  (R with data.table and R.utils not available here: skipped)"
fi

# ============================================================================
section "CP-02: launcher refuses without SLURM_PARTITION / SLURM_ACCOUNT"
out="$(cd /tmp && env SLURM_PARTITION=testpart "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "REFUSED: SLURM_ACCOUNT is not set" && ok "SLURM_ACCOUNT unset: refused" || bad "account: rc=$rc $out"
out="$(cd /tmp && env SLURM_ACCOUNT=testacct "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "REFUSED: SLURM_PARTITION is not set" && ok "SLURM_PARTITION unset: refused" || bad "partition: rc=$rc $out"

section "CP-02 / CP-03: default dry run from /tmp"
out="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ok "dry run exits 0" || bad "dry run: rc=$rc $(tail -5 <<< "$out")"
sb="$(grep '\[DRY-RUN\]' <<< "$out")"
nsb="$(wc -l <<< "$sb")"
[[ "$(grep -c -- '--partition=testpart --account=testacct' <<< "$sb")" -eq "$nsb" ]] && ok "partition and account from the environment on all ${nsb} sbatch lines" || bad "site args missing on some line"
logs="$(grep -o -- '--\(output\|error\)=[^ ]*' <<< "$sb")"
[[ -n "$logs" ]] && ! grep -qv -- "=${C}/logs/" <<< "$logs" && ok "every --output/--error is absolute, under ${C}/logs" || bad "log paths: $(grep -v -- "=${C}/logs/" <<< "$logs" | head -3)"
has "$out" "deferred: PRS COLOC VALIDATION GXG MRMEGA MULTISUSIE (RUN_*=false)" && ok "prints 'deferred: PRS COLOC VALIDATION GXG MRMEGA MULTISUSIE (RUN_*=false)'" || bad "deferred line missing"
grep -q 'submit_prs_array\|colocalization\|PRS validation\|submit_gxg_array' <<< "$sb" && bad "a deferred step was submitted" || ok "no sbatch for PRS, coloc, validation or GxG"
has "$sb" "run record finalise: sbatch" && grep -q -- '--dependency=afterany:dry1:dry2:' <<< "$(grep 'finalise' <<< "$sb")" && ok "finalise job waits on every job (afterany)" || bad "finalise line"
[[ ! -e "${C}/results" ]] && ok "a dry run creates no run record" || bad "dry run wrote ${C}/results"

section "CP-03: RUN_* gates"
out="$(cd /tmp && env "${SITE[@]}" RUN_PRS=true "$L" --dry-run 2>&1)"
grep -q 'submit_prs_array.sh os' <<< "$(grep '\[DRY-RUN\]' <<< "$out")" && ok "RUN_PRS=true prints the PRS sbatch" || bad "RUN_PRS=true: no PRS sbatch"
has "$out" "deferred: COLOC VALIDATION GXG MRMEGA MULTISUSIE (RUN_*=false)" && ok "RUN_PRS=true: deferred list shrinks" || bad "deferred with RUN_PRS"
out="$(cd /tmp && env "${SITE[@]}" RUN_GXG=true "$L" --dry-run 2>&1)"
gx="$(grep '\[DRY-RUN\] GxG' <<< "$out")"
[[ "$(grep -c -- '--dependency=afterok:dry15:dry16:dry17 ' <<< "$gx")" -eq 3 ]] && grep -q -- '--array=0-4 ' <<< "$gx" \
    && ok "RUN_GXG without PRS: GxG (one job per trait, three traits since 11 Dec 2026, D1) waits on the three combine jobs (dry15-17: step 1a, the unrelated set, is dry2); one task for POOLED + each of the 4 bundle strata" || bad "GxG dependency: $gx"
grep -q -- 'afterok: \|afterok::\|afterok:$\|--dependency= ' <<< "$out" && bad "an empty job id in a dependency" || ok "no empty job id in any dependency"
out="$(cd /tmp && env "${SITE[@]}" RUN_PRS=true RUN_COLOC=true RUN_VALIDATION=true RUN_GXG=true RUN_MRMEGA=true RUN_MULTISUSIE=true "$L" --dry-run 2>&1)"
has "$out" "deferred: none" && [[ "$(grep -c '\[DRY-RUN\] \(PRS\|colocalization\|PRS validation\|GxG\)' <<< "$out")" -eq 10 ]] && ok "all RUN_*=true: every step submitted (PRS, coloc and GxG once per trait for three traits since 11 Dec 2026, D1, validation once)" || bad "all on: $(grep -c '\[DRY-RUN\] \(PRS\|colocalization\|PRS validation\|GxG\)' <<< "$out") jobs"
out="$(cd /tmp && env "${SITE[@]}" RUN_VALIDATION=true "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "RUN_VALIDATION=true needs RUN_PRS=true" && ok "RUN_VALIDATION without RUN_PRS: refused" || bad "validation alone: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" RUN_PRS=yes "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "RUN_PRS=yes; use true or false" && ok "RUN_PRS=yes: refused" || bad "RUN_PRS=yes: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" STRATUM_MIN_N=50 "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "the scripts read MIN_STRATUM_N" && ok "STRATUM_MIN_N (read by no script): refused" || bad "STRATUM_MIN_N: rc=$rc"

section "Traits and survival columns follow the settings file (this study: mrd_level; efs, os with <trait>_time / <trait>_event; binary mrd out since 11 Dec 2026, D1)"
check "built-in defaults carry nothing study-specific: TRAITS_LIST, SURVIVAL_TRAITS, QUANTITATIVE_TRAITS, COX_STRATA, COX_EXTRA_COVARIATES, FACTOR_COVARIATES, SUBSET_LINKED_COLUMNS, EOI_PROTOCOL_DAY, PRS_ANCESTRY_PROPS empty; TIME_ORIGIN diagnosis" \
    bash -c "for n in TRAITS_LIST SURVIVAL_TRAITS QUANTITATIVE_TRAITS COX_STRATA COX_EXTRA_COVARIATES FACTOR_COVARIATES SUBSET_LINKED_COLUMNS EOI_PROTOCOL_DAY COLUMN_LEVELS PRS_ANCESTRY_PROPS; do grep -q \"\\\"\$n||\" '$REPO/bin/run_record.sh' || exit 1; done; grep -q '\"TIME_ORIGIN|diagnosis|' '$REPO/bin/run_record.sh'"
out="$(bash -c 'source "$1/bin/run_record.sh"; for n in TRAITS_LIST SURVIVAL_TRAITS QUANTITATIVE_TRAITS TIME_ORIGIN COX_STRATA COX_EXTRA_COVARIATES FACTOR_COVARIATES; do printf "%s=%s;" "$n" "$(rr_default $n)"; done' _ "$C")"
[[ "$out" == "TRAITS_LIST=mrd_level,efs,os;SURVIVAL_TRAITS=efs,os;QUANTITATIVE_TRAITS=mrd_level;TIME_ORIGIN=eoi;COX_STRATA=;COX_EXTRA_COVARIATES=mrd_level;FACTOR_COVARIATES=cyto_risk:favorable;" ]] \
    && ok "config/gwas_settings.txt (17 Nov 2026; binary mrd out 11 Dec 2026, D1): trait.<name> lines give mrd_level quantitative, efs/os survival; eoi; no Cox strata; mrd_level one trend term; cyto_risk factor (reference favorable, 18 Nov)" || bad "settings values: $out"
out="$(SETTINGS_FILE=none bash -c 'source "$1/bin/run_record.sh"; printf "[%s][%s]" "$(rr_default TRAITS_LIST)" "$(rr_default TIME_ORIGIN)"' _ "$C")"
[[ "$out" == "[][diagnosis]" ]] && ok "SETTINGS_FILE=none: the built-in defaults only (no traits, TIME_ORIGIN diagnosis)" || bad "none: $out"
out="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"
! grep -q 'GWAS mrd (' <<< "$out" && grep -q 'GWAS mrd_level (quantitative) / EUR' <<< "$out" && grep -q 'GWAS efs (survival) / EUR' <<< "$out" && grep -q 'GWAS os (survival) / EUR' <<< "$out" \
    && ok "dry run: mrd_level quantitative, efs and os survival; no mrd GWAS (binary MRD out since 11 Dec 2026, D1)" || bad "trait models: $(grep 'GWAS ' <<< "$out" | head -4)"
! has "$out" "WARNING" && ok "default dry run on the stub bundle: no warning (eoi_day, mrd_level, study_group present)" || bad "warnings: $(grep WARNING <<< "$out")"
# the survival clock and the MRD trend term reach the survival tasks only; the subset reaches every task
COVS_B="sex,age_at_diagnosis,wbc_dx_log10,cyto_risk,PC1,PC2,PC3,PC4,PC5"
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR efs survival 2>&1)"
grep -q -- '--time_origin eoi --eoi_col eoi_day ' <<< "$out" && ! grep -q -- '--cox_strata' <<< "$out" && grep -q -- "--factor_covariates cyto_risk:favorable " <<< "$out" \
    && grep -q -- "--covariates ${COVS_B},mrd_level " <<< "$out" \
    && ok "survival task (settings file): --time_origin eoi --eoi_col eoi_day, mrd_level one covariate (no Cox strata), cyto_risk a factor" || bad "survival flags: $(tail -1 <<< "$out")"
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR mrd_level quantitative 2>&1)"
grep -q -- '--trait mrd_level --model quantitative ' <<< "$out" && ! grep -q -- '--time_origin\|--cox_strata' <<< "$out" \
    && ok "quantitative task (mrd_level): --model quantitative, no survival flags" || bad "quantitative: $(tail -1 <<< "$out")"
out="$(cd /tmp && DRY_RUN=1 COX_STRATA=mrd_level COX_EXTRA_COVARIATES= COVARIATES=sex,age_at_diagnosis bash "$G" EUR os survival 2>&1)"
grep -q -- '--covariates sex,age_at_diagnosis ' <<< "$out" && grep -q -- '--cox_strata mrd_level' <<< "$out" \
    && ok "the stratified option stays (COX_STRATA=mrd_level COX_EXTRA_COVARIATES=): one baseline per MRD level, no MRD covariate" || bad "stratified option: $(tail -1 <<< "$out")"
out="$(cd /tmp && DRY_RUN=1 COX_EXTRA_COVARIATES=mrd_level COVARIATES=sex,age_at_diagnosis bash "$G" EUR mrd binary 2>&1)"
grep -q -- '--covariates sex,age_at_diagnosis ' <<< "$out" && ! grep -q -- '--time_origin' <<< "$out" \
    && ok "COX_EXTRA_COVARIATES and TIME_ORIGIN leave a binary task alone" || bad "binary with Cox extras: $(tail -1 <<< "$out")"
out="$(cd /tmp && DRY_RUN=1 SAMPLE_SUBSET=study_group=REDIAL bash "$G" EUR mrd binary 2>&1)"
grep -q -- '--sample_subset study_group=REDIAL' <<< "$out" && ok "SAMPLE_SUBSET reaches the task as --sample_subset" || bad "subset flag: $(tail -1 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" SAMPLE_SUBSET=study_group=REDIAL "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "needs a RUN_LABEL" && ok "SAMPLE_SUBSET without RUN_LABEL: refused (it would overwrite the full-cohort results)" || bad "subset no label: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" SAMPLE_SUBSET=study_group=REDIAL RUN_LABEL=redial_only "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ! has "$out" "WARNING" && has "$out" "results/redial_only" && ok "SAMPLE_SUBSET=study_group=REDIAL RUN_LABEL=redial_only: accepted, results under results/redial_only" || bad "subset with label: rc=$rc $(grep -i 'warn\|refused' <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" SAMPLE_SUBSET=study_group=NOPE RUN_LABEL=nope "$L" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "no row of" && ok "SAMPLE_SUBSET matching no row: a launch refuses" || bad "subset no match: rc=$rc $(tail -2 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" SAMPLE_SUBSET=study_group=REDIAL RUN_LABEL=redial_only RUN_GXG=true RUN_PRS=true "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "GxG" && ok "SAMPLE_SUBSET with RUN_GXG / RUN_PRS: accepted (GxG and PRS validation apply the subset now)" || bad "subset + gxg: rc=$rc $(grep REFUSED <<< "$out")"
grep -q -- '--sample_subset ${SAMPLE_SUBSET}' "${C}/slurm/submit_gxg_array.sh" && grep -q -- '--time_origin ${TIME_ORIGIN:-$(rr_default TIME_ORIGIN)} --eoi_col' "${C}/slurm/submit_gxg_array.sh" \
    && grep -q -- '--sample_subset "${SAMPLE_SUBSET}"' "${C}/slurm/submit_prs_array.sh" && grep -q -- '--time_origin "${TIME_ORIGIN:-$(rr_default TIME_ORIGIN)}" --eoi_col' "${C}/slurm/submit_prs_array.sh" \
    && ok "GxG and PRS validation get TIME_ORIGIN / EOI_COL / SAMPLE_SUBSET (and GxG FACTOR_COVARIATES, COX_EXTRA_COVARIATES)" || bad "downstream args"
! grep -q 'DOWNSTREAM_TIME_ORIGIN' "${C}/slurm/submit_full_pipeline.sh" && ok "the 'PRS validation and GxG still count from diagnosis' note is gone" || bad "downstream note still there"
# MRD arms (decided 17 Nov 2026): the whole cohort with mrd_level as a trend term, then MRD+ and MRD-
out="$(cd /tmp && env "${SITE[@]}" SAMPLE_SUBSET=mrd=1 RUN_LABEL=x "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "so mrd_level cannot be a trait inside it (set TRAITS_LIST=efs,os)" && ok "an MRD subset with the MRD trait (mrd_level; mrd stays in SUBSET_LINKED_COLUMNS after 11 Dec 2026, D1): refused, saying TRAITS_LIST=efs,os" || bad "mrd trait in subset: rc=$rc $(grep REFUSED <<< "$out")"
# the subset column itself as a trait inside its own subset, with a linked column, both named in one refusal: SB declares
# trait.mrd = binary again, as a study with a binary trait would (this study's settings have no mrd trait since D1)
out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" SAMPLE_SUBSET=mrd=1 RUN_LABEL=x "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "so mrd mrd_level cannot be a trait inside it (set TRAITS_LIST=efs,os)" && ok "an MRD subset with the subset column itself (mrd) and a linked column (mrd_level) as traits (SB): refused, naming both, saying TRAITS_LIST=efs,os" || bad "subset column as a trait in its own subset (SB): rc=$rc $(grep REFUSED <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" SAMPLE_SUBSET=mrd=0 RUN_LABEL=x TRAITS_LIST=efs,os "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "so mrd_level cannot be a covariate inside it (set COX_EXTRA_COVARIATES=)" && ok "an MRD subset with the MRD trend covariate: refused, saying COX_EXTRA_COVARIATES=" || bad "mrd covariate in subset: rc=$rc $(grep REFUSED <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" ARM=mrd_pos "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ! has "$out" "WARNING" && has "$out" "Traits:    efs os" && has "$out" "results/mrd_pos (RUN_LABEL=mrd_pos)" \
    && grep -qP '^  SAMPLE_SUBSET\tmrd=1\tarm:mrd_pos$' <<< "$out" && grep -qP '^  COX_EXTRA_COVARIATES\t\tarm:mrd_pos$' <<< "$out" \
    && ok "ARM=mrd_pos: EFS and OS in mrd=1, no MRD covariate, results/mrd_pos; params.tsv says arm:mrd_pos" || bad "arm: rc=$rc $(grep -i 'warn\|refused\|traits' <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" ARM=all "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(grep -c '^=== ARM=' <<< "$out")" -eq 3 ]] && has "$out" "=== ARM=mrd_neg ===" && has "$out" "results/mrd_neg (RUN_LABEL=mrd_neg)" \
    && ok "ARM=all: the whole cohort, mrd_pos and mrd_neg (ARM_ALL), one launch each" || bad "arm all: rc=$rc $(grep '^===\|REFUSED' <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" ARM=nope "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "ARM=nope: no arm.nope line in" && has "$out" "(arms: mrd_pos mrd_neg pooled_unadjusted study_cohort survival_frailty survival_unrelated survival_spagrm het_keep_all)" && ok "ARM naming no arm.<label>: refused, listing the arms (binary_grm and binary_unrelated commented out since 11 Dec 2026, D1)" || bad "arm nope: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" QUANTITATIVE_TRAITS=mrd_level,efs "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "efs is in both SURVIVAL_TRAITS and QUANTITATIVE_TRAITS" && ok "a trait in both model lists: refused" || bad "both lists: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" COX_STRATA=mrd_level "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "mrd_level is both COX_STRATA and in COX_EXTRA_COVARIATES" && ok "stratified on and adjusted for mrd_level at once: refused" || bad "strata + extra: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" COX_STRATA= COX_EXTRA_COVARIATES=sex "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "sex is in both COVARIATES and COX_EXTRA_COVARIATES" && ok "COX_EXTRA_COVARIATES repeating a default covariate (sex, from the bundle's covariates.txt): refused" || bad "extra repeats covariate: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" TIME_ORIGIN=landmark "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "TIME_ORIGIN" && ok "TIME_ORIGIN=landmark (not eoi or diagnosis): refused" || bad "time origin domain: rc=$rc"
cut -f1-13,15- "${C}/data/handoff/phenotypes/phenotypes.tsv" > "${W}/no_mrd_level.tsv"
cut -f1-14,16- "${C}/data/handoff/phenotypes/phenotypes.tsv" > "${W}/no_eoi_day.tsv"
out="$(cd /tmp && env "${SITE[@]}" PHENO_IN="${W}/no_eoi_day.tsv" "$L" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "efs: column eoi_day is not in" && ok "TIME_ORIGIN=eoi and no eoi_day column: a launch refuses, naming the trait" || bad "no eoi_day: rc=$rc $(tail -2 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" PHENO_IN="${W}/no_eoi_day.tsv" TIME_ORIGIN=diagnosis "$L" --dry-run 2>&1)"
! has "$out" "column eoi_day" && ok "TIME_ORIGIN=diagnosis: eoi_day not needed" || bad "diagnosis: $(grep 'column eoi_day' <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" PHENO_IN="${W}/no_mrd_level.tsv" TIME_ORIGIN=diagnosis "$L" --dry-run 2>&1)"
has "$out" "efs: column mrd_level is not in" && has "$out" "mrd_level: column mrd_level is not in" && ok "no mrd_level column: the quantitative trait and the survival traits' COX_EXTRA_COVARIATES both name it" || bad "no mrd_level: $(grep -i warn <<< "$out")"
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR efs survival 2>&1)"
grep -q -- '--time_col efs_time --event_col efs_event ' <<< "$out" && ok "efs reads efs_time / efs_event" || bad "efs columns: $(tail -1 <<< "$out")"
out="$(cd /tmp && DRY_RUN=1 TIME_COL_efs=efs_days bash "$G" EUR efs survival 2>&1)"
grep -q -- '--time_col efs_days --event_col efs_event ' <<< "$out" && ok "TIME_COL_efs overrides efs only" || bad "override: $(tail -1 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" TIME_COL=x "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "set TIME_COL_<trait>" && ok "a global TIME_COL is refused (each trait has its own)" || bad "TIME_COL: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE=none TRAITS_LIST=mrd,dfs SURVIVAL_TRAITS=dfs "$L" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "dfs: column dfs_time is not in" && ok "a launch refuses a trait whose columns the phenotype file lacks" || bad "missing columns: rc=$rc $(tail -2 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" TRAITS_LIST=mrd_level,dfs "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "trait dfs (TRAITS_LIST) is not declared in ${C}/config/gwas_settings.txt (add trait.dfs = binary | quantitative | survival)" && ok "a trait the settings file does not declare: refused" || bad "undeclared: rc=$rc $(grep REFUSED <<< "$out")"
rm -rf "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR "$L" 2>&1)"
RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"
grep -qP '^SURVIVAL_COLUMNS\tefs:efs_time/efs_event,os:os_time/os_event\tderived$' "${RD%/}/params.tsv" && ok "params.tsv records each survival trait's columns" || bad "params: $(tail -2 "${RD%/}/params.tsv")"
grep -qP '^TIME_ORIGIN\teoi\tsettings$' "${RD%/}/params.tsv" && grep -qP '^COX_STRATA\t\tsettings$' "${RD%/}/params.tsv" && grep -qP '^EOI_COLUMN\teoi_day\tderived$' "${RD%/}/params.tsv" \
    && grep -qP '^QUANTITATIVE_TRAITS\tmrd_level\tsettings$' "${RD%/}/params.tsv" && grep -qP '^COX_EXTRA_COVARIATES\tmrd_level\tsettings$' "${RD%/}/params.tsv" \
    && grep -qP "^SETTINGS_FILE\t${C}/config/gwas_settings.txt\tderived$" "${RD%/}/params.tsv" && grep -qP '^MAC_MIN\t10\tsettings$' "${RD%/}/params.tsv" \
    && ok "params.tsv records each value's source (settings), the clock (EOI_COLUMN eoi_day), the MRD trend term and the settings file read" || bad "params 17 Nov: $(grep -P 'TIME_ORIGIN|COX_|EOI|QUANT|SETTINGS' "${RD%/}/params.tsv")"
rm -rf "${C:?}/results" "${C:?}/logs"

section "Owner decision D1 (11 Dec 2026): binary end-of-induction MRD is out of this study's GWAS; the binary model stays"
# d1_scan FILE: the traits FILE declares binary (neither survival nor quantitative), and the arms whose TRAITS_LIST names
# mrd, as the settings parser reads them (commented lines are not read)
d1_scan() {
    SETTINGS_FILE="$1" bash -c 'source "$2/bin/run_record.sh"; gs_load >/dev/null 2>&1 || { printf unreadable; exit 0; }
        b=""; for t in "${GS_TRAITS[@]}"; do [[ ",${GS_VALUE[SURVIVAL_TRAITS]:-},${GS_VALUE[QUANTITATIVE_TRAITS]:-}," == *",$t,"* ]] || b+="${b:+,}$t"; done
        a=""; for l in "${GS_ARMS[@]}"; do for tok in ${GS_ARM[$l]}; do [[ "$tok" == TRAITS_LIST=* && ",${tok#TRAITS_LIST=}," == *",mrd,"* ]] && a+="${a:+,}$l"; done; done
        printf "binary=%s;mrd_arms=%s;traits=%s" "$b" "$a" "${GS_VALUE[TRAITS_LIST]:-}"' _ "$1" "$C"
}
ST="${C}/config/gwas_settings.txt"
o1="$(d1_scan "$ST")"; o2="$(d1_scan "$SB")"
[[ "$o1" == "binary=;mrd_arms=;traits=mrd_level,efs,os" && "$o2" == "binary=mrd;mrd_arms=binary_grm,binary_unrelated;traits=mrd,mrd_level,efs,os" ]] \
    && ! grep -qE '^[[:space:]]*trait\.[^[:space:]=]+[[:space:]]*=[[:space:]]*binary([[:space:]#]|$)' "$ST" \
    && ! grep -qE '^[[:space:]]*arm\.[^#]*TRAITS_LIST=([^[:space:]#]*,)?mrd(,|[[:space:]#]|$)' "$ST" \
    && grep -qx '# trait.mrd       = binary          # end-of-induction MRD >= 0.01 % (0/1)' "$ST" \
    && grep -q '^#   out: owner decision 11 Dec 2026 (D1) - binary end-of-induction MRD is not analysed in this study; MRD enters as$' "$ST" \
    && ok "config/gwas_settings.txt (11 Dec 2026, owner decision D1): no trait declared binary and no arm runs TRAITS_LIST=mrd (the same scan finds trait.mrd and both binary arms in SB, so it is not blind); the commented lines kept, with the reason" \
    || bad "D1 settings: study [$o1] SB [$o2] $(grep -nE '^[[:space:]]*(trait\.[^=]*=[[:space:]]*binary|arm\..*TRAITS_LIST=[^[:space:]]*mrd)' "$ST")"
out="$(cd /tmp && env "${SITE[@]}" TRAITS_LIST=mrd "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"; rc2=$?
[[ $rc -eq 2 && $rc2 -eq 0 ]] && has "$out" "REFUSED: trait mrd (TRAITS_LIST) is not declared in ${ST} (add trait.mrd = binary | quantitative | survival)" \
    && has "$o2" "Traits:    mrd_level efs os" && ! grep -q '\[DRY-RUN\] GWAS [^ ]* (binary)' <<< "$o2" \
    && grep -q "unrelated sets (survival / binary traits): sbatch .*submit_unrelated_set.sh auto none$" <<< "$o2" \
    && ok "this study's launch after D1: TRAITS_LIST=mrd refused (not declared); the default dry run fits mrd_level, efs and os, no binary GWAS, and step 1a for the survival traits only (modes auto none)" \
    || bad "D1 launch: rc=$rc/$rc2 $(grep -h 'REFUSED\|Traits:\|unrelated sets' <<< "$out$o2" | head -4)"

section "F: the settings file (config/gwas_settings.txt; SETTINGS_FILE): read, overridden, checked line by line"
out="$(cd /tmp && env "${SITE[@]}" TIME_ORIGIN=diagnosis MAC_MIN=20 "$L" --dry-run 2>&1)"
grep -qP '^  TIME_ORIGIN\tdiagnosis\tenvironment$' <<< "$out" && grep -qP '^  MAC_MIN\t20\tenvironment$' <<< "$out" && grep -qP '^  MIN_STRATUM_N\t50\tsettings$' <<< "$out" \
    && ok "an environment variable beats the settings file (TIME_ORIGIN, MAC_MIN: environment), the rest stay settings" || bad "env override: $(grep -P 'TIME_ORIGIN|MAC_MIN|MIN_STRATUM_N' <<< "$out")"
printf '# a comment\nMAC_MIN = 20\n\nNOT_A_SETTING = 3\n' > "${W}/bad_key.txt"
out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="${W}/bad_key.txt" "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: ${W}/bad_key.txt line 4: unknown setting 'NOT_A_SETTING'" && ok "an unknown setting: refused, naming file and line" || bad "unknown key: rc=$rc $out"
printf 'trait.mrd = binary\nMIN_STRATUM_N = fifty\nTIME_ORIGIN = landmark\n' > "${W}/bad_value.txt"
out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="${W}/bad_value.txt" "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "line 2: MIN_STRATUM_N = fifty; use a whole number >= 1" && has "$out" "line 3: TIME_ORIGIN = landmark; use eoi or diagnosis" \
    && ok "values outside their domain: refused, naming each line" || bad "bad value: rc=$rc $out"
printf 'MAC_MIN = 20\nMAC_MIN = 30\n' > "${W}/dup.txt"
out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="${W}/dup.txt" "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "line 2: MAC_MIN is already set on line 1" && ok "a setting given twice: refused" || bad "dup: rc=$rc $out"
awk -F'\t' 'BEGIN {OFS = "\t"} {print $0, (NR == 1 ? "case_status\tbmi" : (NR % 2) "\t" 20 + NR)}' "${C}/data/handoff/phenotypes/phenotypes.tsv" > "${W}/generic.tsv"
out="$(cd "${C}/config" && env "${SITE[@]}" SETTINGS_FILE=gwas_settings.example_generic.txt PHENO_IN="${W}/generic.tsv" "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ! has "$out" "WARNING" && has "$out" "GWAS case_status (binary) / EUR" && has "$out" "GWAS bmi (quantitative) / EUR" && ! has "$out" "(survival)" \
    && grep -qP '^  COVARIATES\tsex,age_at_diagnosis,wbc_dx_log10,cyto_risk,PC1,PC2,PC3,PC4\tbundle$' <<< "$out" && grep -qP '^  TIME_ORIGIN\tdiagnosis\tsettings$' <<< "$out" \
    && ok "config/gwas_settings.example_generic.txt (a relative SETTINGS_FILE): one binary and one quantitative trait, 4 PCs, no survival: dry-runs clean" || bad "generic: rc=$rc $(grep -i 'warn\|refused\|GWAS ' <<< "$out" | head -5)"
out="$("${C}/bin/check_handoff_bundle.sh" "${C}/data/handoff" --no-sha --allow-missing-tools --settings "${C}/config/gwas_settings.example_generic.txt" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "lacks column 'case_status' (needed by trait case_status" && ok "the bundle checker reads the same settings: the generic example needs case_status" || bad "checker generic: rc=$rc $out"
# POOLED (the whole cohort) and the study-cohort sensitivity arm (E)
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=POOLED,EUR "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "POOLED is the whole cohort; list it alone" && ok "STRATA_LIST=POOLED,EUR: refused (the cohort would be counted twice)" || bad "pooled+eur: rc=$rc"
out="$(cd /tmp && DRY_RUN=1 VARIANT_INCLUDE=results/mrmega/lead_snps.txt FACTOR_COVARIATES=cyto_risk:favorable,study_group:@largest bash "$G" POOLED efs survival 2>&1)"
grep -q -- "--tractor_prefix ${C}/data/tractor/cohort/chr1 " <<< "$out" && grep -q -- "--variant_include ${C}/results/mrmega/lead_snps.txt" <<< "$out" \
    && grep -q -- '--study_term strata --study_col study_group ' <<< "$out" && grep -q -- '--factor_covariates cyto_risk:favorable ' <<< "$out" \
    && has "$out" "Study term: study_group is this survival trait's study term (COX_STUDY_TERM=strata), so FACTOR_COVARIATES' study_group:@largest is left out of its --factor_covariates" \
    && grep -q -- "--phenotype ${C}/results/pcair/cohort.phenotypes.with_pcs.tsv" <<< "$out" \
    && ok "POOLED survival task: data/tractor/cohort/ files, cohort PCs, VARIANT_INCLUDE; study_group its study term (strata, 1 Dec 2026), so FACTOR_COVARIATES' study_group:@largest is left out of it, said in the log" || bad "pooled task: $(tail -2 <<< "$out")"
out="$(cd /tmp && DRY_RUN=1 VARIANT_INCLUDE=results/mrmega/lead_snps.txt FACTOR_COVARIATES=cyto_risk:favorable,study_group:@largest bash "$G" POOLED mrd binary 2>&1)"
grep -q -- '--factor_covariates cyto_risk:favorable,study_group:@largest' <<< "$out" && ! grep -q -- '--study_' <<< "$out" && ! has "$out" "Study term:" \
    && ok "POOLED binary task: study_group stays a factor (reference @largest), no study term" || bad "pooled binary task: $(tail -1 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" ARM=study_cohort "$L" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "VARIANT_INCLUDE=results/mrmega/lead_snps.txt: ${C}/results/mrmega/lead_snps.txt is missing or lists no variant" && ok "ARM=study_cohort before the lead-SNP list exists: a launch refuses" || bad "study arm: rc=$rc $(tail -2 <<< "$out")"
printf 'MarkerName\tChromosome\tPosition\tEA\tNEA\tNcohort\tP-value_association\n1:100:A:G\t1\t100\tG\tA\t3\t1e-9\n1:200000:A:G\t1\t200000\tG\tA\t3\t1e-10\n1:900000:A:G\t1\t900000\tG\tA\t3\t1e-8\n2:5:A:G\t2\t5\tG\tA\t3\t0.5\n' > "${W}/os.mrmega.result"
# the validity flags slurm/submit_mrmega.sh writes beside each result (decision SP-3, 1 Dec 2026): all testable here
tflags() {   # tflags FILE MODEL [untestable_id:strata ...]
    local f="$1" model="$2"; shift 2
    { printf '## model=%s\n## trait=os\nMARKERNAME\tN_STRATA\tN_UNTESTABLE\tUNTESTABLE_STRATA\tTESTABLE\n' "$model"
      for v in 1:100:A:G 1:200000:A:G 1:900000:A:G 2:5:A:G 2:200:A:G 3:300:A:G; do
          local u="none"; for x in "$@"; do [[ "${x%%=*}" == "$v" ]] && u="${x#*=}"; done
          [[ "$u" == none ]] && printf '%s\t3\t0\tnone\t1\n' "$v" || printf '%s\t3\t1\t%s\t0\n' "$v" "$u"
      done; } > "$f"
}
tflags "${W}/os.testable.tsv" survival
out="$("${C}/bin/mrmega_lead_snps.sh" --output "${W}/lead.txt" "${W}/os.mrmega.result" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(grep -v '^#' "${W}/lead.txt" | paste -sd, -)" == "1:200000:A:G,1:900000:A:G" ]] && has "$out" "3 variant(s) below P = 1e-5" \
    && ok "mrmega_lead_snps.sh: below LEAD_SNP_P (1e-5, the settings file), one lead per 500 kb (1:100 sits within 500 kb of the stronger 1:200000)" || bad "lead snps: rc=$rc $out $(cat "${W}/lead.txt")"
"${C}/bin/mrmega_lead_snps.sh" --p 1e-12 --output "${W}/lead0.txt" "${W}/os.mrmega.result" >/dev/null 2>&1; rc=$?
[[ $rc -eq 1 && ! -e "${W}/lead0.txt" ]] && ok "mrmega_lead_snps.sh: nothing below P: exit 1, no file (no arm on an empty list)" || bad "lead none: rc=$rc"
# SP-3: a lead of a survival (or binary) trait counts only when every stratum estimate behind it is testable
mkdir -p "${W}/floor" "${W}/floor_q" "${W}/nofloor"
cp "${W}/os.mrmega.result" "${W}/floor/"; cp "${W}/os.mrmega.result" "${W}/floor_q/"; cp "${W}/os.mrmega.result" "${W}/nofloor/"
tflags "${W}/floor/os.testable.tsv" survival "1:200000:A:G=AFR"
out="$("${C}/bin/mrmega_lead_snps.sh" --output "${W}/floor/lead.txt" "${W}/floor/os.mrmega.result" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(grep -v '^#' "${W}/floor/lead.txt" | paste -sd, -)" == "1:100:A:G,1:900000:A:G" ]] \
    && has "$out" "Validity floor: 1 variant(s) below P = 1e-5 left out, a stratum estimate behind each untestable: 1:200000:A:G (untestable in AFR)" \
    && has "$out" "(2 variant(s) below P = 1e-5 with every stratum testable; 1 left out as untestable)" \
    && grep -q '^# validity floor (SP-3): a lead counts only when every stratum estimate behind it is testable; 1 left out as untestable$' "${W}/floor/lead.txt" \
    && ok "SP-3 mrmega_lead_snps.sh: survival, 1:200000 untestable in AFR: left out, counted and named (log and the list's '#' line); 1:100 then leads its locus" || bad "lead floor: rc=$rc $out $(cat "${W}/floor/lead.txt" 2>&1)"
tflags "${W}/floor_q/os.testable.tsv" quantitative "1:200000:A:G=AFR"
out="$("${C}/bin/mrmega_lead_snps.sh" --output "${W}/floor_q/lead.txt" "${W}/floor_q/os.mrmega.result" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(grep -v '^#' "${W}/floor_q/lead.txt" | paste -sd, -)" == "1:200000:A:G,1:900000:A:G" ]] \
    && grep -q 'os.mrmega.result: not applied (model quantitative: the floor concerns survival and binary traits)' "${W}/floor_q/lead.txt" \
    && ok "SP-3 mrmega_lead_snps.sh: a quantitative trait's flags ('## model=quantitative') do not filter, and the list says so" || bad "lead floor quantitative: rc=$rc $out"
out="$("${C}/bin/mrmega_lead_snps.sh" --output "${W}/nofloor/lead.txt" "${W}/nofloor/os.mrmega.result" 2>&1)"; rc=$?
out2="$("${C}/bin/mrmega_lead_snps.sh" --no_validity_floor --output "${W}/nofloor/lead2.txt" "${W}/nofloor/os.mrmega.result" 2>&1)"; rc2=$?
[[ $rc -eq 1 && ! -e "${W}/nofloor/lead.txt" && $rc2 -eq 0 && "$(grep -v '^#' "${W}/nofloor/lead2.txt" | paste -sd, -)" == "1:200000:A:G,1:900000:A:G" ]] \
    && has "$out" "no ${W}/nofloor/os.testable.tsv (the validity flags slurm/submit_mrmega.sh writes since 1 Dec 2026)" && grep -q 'not applied (--no_validity_floor)' "${W}/nofloor/lead2.txt" \
    && ok "SP-3 mrmega_lead_snps.sh: a result without its <trait>.testable.tsv is refused (exit 1, no list); --no_validity_floor lists it and says the floor was not applied" || bad "lead no flags: rc=$rc/$rc2 $out $out2"
# 30 Nov 2026: the K = 2 path. The fixed-effect table pools only variants in both strata (CP-23: one
# stratum's estimate is never shown as pooled), and the lead-SNP script reads it, and an MR-MEGA
# .result.tsv with its '##' lines, by column name
if python3 -c 'import pandas' >/dev/null 2>&1; then
    { printf '## beta_source=BETA_TOTAL\nMARKERNAME\tCHROMOSOME\tPOSITION\tEA\tNEA\tEAF\tN\tBETA\tSE\n'
      printf '1:100:A:G\t1\t100\tG\tA\t0.2\t100\t0.5\t0.05\n2:200:A:G\t2\t200\tG\tA\t0.2\t100\t0.01\t0.05\n3:300:A:G\t3\t300\tG\tA\t0.2\t100\t0.9\t0.05\n'; } > "${W}/fe_a.tsv"
    { printf '## beta_source=BETA_TOTAL\nMARKERNAME\tCHROMOSOME\tPOSITION\tEA\tNEA\tEAF\tN\tBETA\tSE\n'
      printf '1:100:A:G\t1\t100\tG\tA\t0.2\t80\t0.4\t0.05\n2:200:A:G\t2\t200\tG\tA\t0.2\t80\t-0.01\t0.05\n'; } > "${W}/fe_b.tsv"
    out="$(python3 -I "${C}/bin/sumstats_to_mrmega.py" --fixed_effect --inputs "${W}/fe_a.tsv,${W}/fe_b.tsv" --strata A,B --output "${W}/os.fixed_effect.tsv" 2>&1)"; rc=$?
    solo="$(awk -F'\t' '!/^##/ && $1 == "3:300:A:G" {print $7 "|" $8 "|" $9 "|" $10}' "${W}/os.fixed_effect.tsv")"
    [[ $rc -eq 0 && "$solo" == "NA|NA|NA|1" ]] && has "$out" "1 in one stratum only, not pooled (NA)" && grep -q '^## method=.*a variant in one stratum only is not pooled (NA)$' "${W}/os.fixed_effect.tsv" \
        && ok "K = 2 fixed effect: a variant in one stratum only (BETA 0.9, P ~ 0 there) gets NA BETA / SE / P, N_STRATA 1; the header says so" || bad "fixed effect CP-23: rc=$rc solo=$solo $out"
    out="$("${C}/bin/mrmega_lead_snps.sh" --p 1e-5 --output "${W}/lead_fe.txt" "${W}/os.fixed_effect.tsv" 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(grep -v '^#' "${W}/lead_fe.txt" | paste -sd, -)" == "1:100:A:G" ]] && has "$out" "1 variant(s) below P = 1e-5" \
        && ok "mrmega_lead_snps.sh reads <trait>.fixed_effect.tsv ('##' lines, MARKERNAME / CHROMOSOME / POSITION / P): the pooled lead only, not the single-stratum variant" || bad "lead fixed effect: rc=$rc $out"
    { printf '## method=MR-MEGA\n## pc_axes=1\n'; cat "${W}/os.mrmega.result"; } > "${W}/os.mrmega.result.tsv"
    out="$("${C}/bin/mrmega_lead_snps.sh" --output "${W}/lead_tsv.txt" "${W}/os.mrmega.result.tsv" 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(grep -v '^#' "${W}/lead_tsv.txt" | paste -sd, -)" == "1:200000:A:G,1:900000:A:G" ]] && ok "... and an MR-MEGA .result.tsv with its '##' lines, as the plain .result" || bad "lead result.tsv: rc=$rc $out"
fi

# ============================================================================
section "Study-cohort sensitivity: each lead SNP of the unadjusted refit beside the study-adjusted one (bin/lead_snp_comparison.sh)"
LC="${C}/bin/lead_snp_comparison.sh"; TD="${W}/leadcmp"; rm -rf "${TD:?}"; mkdir -p "$TD"
# toy primary (no study covariate) and comparison (study_group added); the columns in another order in each
{ printf '## trait=os\n## covariates=sex,cyto_risk_unfavorable,PC1\n'
  printf 'STRATUM\tCHR\tPOS\tID\tREF\tALT\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\n'
  printf 'POOLED\t1\t100\t1:100:A:G\tA\tG\t0.50\t0.08\t1e-8\n'        # holds
  printf 'POOLED\t2\t200\t2:200:C:T\tC\tT\t0.30\t0.06\t1e-7\n'        # opposite direction
  printf 'POOLED\t3\t300\t3:300:G:A\tG\tA\t-0.20\t0.04\t2e-6\n'       # P = 0.05 exactly in the comparison
  printf 'POOLED\t4\t400\t4:400:T:C\tT\tC\t0.20\t0.04\t3e-6\n'        # not in the comparison
  printf 'POOLED\t5\t500\t5:500:A:C\tA\tC\t0.25\t0.05\t4e-6\n'        # NA in the comparison
  printf 'POOLED\t6\t600\t6:600:A:T\tA\tT\t0.10\t0.02\t1e-5\n'        # P = LEAD_SNP_P: not a lead
  printf 'POOLED\t7\t700\t7:700:C:G\tC\tG\t0.01\t0.05\t0.2\n'; } | gzip > "${TD}/primary.gz"
{ printf '## trait=os\n## covariates=sex,cyto_risk_unfavorable,PC1,study_group_REDIAL\n'
  printf 'P_TOTAL\tSE_TOTAL\tID\tBETA_TOTAL\n'
  printf '0.001\t0.09\t1:100:A:G\t0.40\n0.01\t0.07\t2:200:C:T\t-0.20\n0.05\t0.05\t3:300:G:A\t-0.10\nNA\tNA\t5:500:A:C\tNA\n0.3\t0.02\t6:600:A:T\t0.05\n'; } | gzip > "${TD}/comparison.gz"
out="$("$LC" --primary "${TD}/primary.gz" --comparison "${TD}/comparison.gz" --output "${TD}/cmp.tsv" 2>&1)"; rc=$?
row() { awk -F'\t' -v id="$1" '!/^##/ && $1 == id {print $10 "|" $11 "|" $12}' "$2"; }
[[ $rc -eq 0 ]] && grep -qx '## lead_rule=P_TOTAL < 1e-5 in the primary model (LEAD_SNP_P)' "${TD}/cmp.tsv" \
    && [[ "$(grep -v '^##' "${TD}/cmp.tsv" | head -1)" == $'ID\tCHR\tPOS\tbeta_primary\tse_primary\tp_primary\tbeta_comparison\tse_comparison\tp_comparison\tsame_direction\tholds\tnote' ]] \
    && [[ "$(grep -v '^##' "${TD}/cmp.tsv" | awk -F'\t' 'NR > 1 {print $1}' | paste -sd, -)" == "1:100:A:G,2:200:C:T,3:300:G:A,4:400:T:C,5:500:A:C" ]] \
    && ok "leads at P_TOTAL < LEAD_SNP_P (1e-5, the settings file; 1e-5 itself is not one), smallest primary P first; columns found by name, in another order in each file" || bad "comparison: rc=$rc $out $(cat "${TD}/cmp.tsv")"
[[ "$(row 1:100:A:G "${TD}/cmp.tsv")" == "yes|yes|holds" ]] && ok "same direction and P 0.001 in the comparison: holds" || bad "holds: $(row 1:100:A:G "${TD}/cmp.tsv")"
[[ "$(row 2:200:C:T "${TD}/cmp.tsv")" == "no|no|opposite_direction" ]] && ok "opposite direction (P 0.01): does not hold" || bad "opposite: $(row 2:200:C:T "${TD}/cmp.tsv")"
[[ "$(row 3:300:G:A "${TD}/cmp.tsv")" == "yes|no|p_not_below_0.05" ]] && ok "same direction, P = 0.05 exactly: does not hold (the rule is P < 0.05)" || bad "P = 0.05: $(row 3:300:G:A "${TD}/cmp.tsv")"
[[ "$(row 4:400:T:C "${TD}/cmp.tsv")" == "NA|no|missing_from_comparison" ]] && grep -qx '## n_missing_from_comparison=1' "${TD}/cmp.tsv" \
    && has "$out" "WARNING: 1 lead SNP(s) not in the comparison model, counted as not holding: 4:400:T:C" \
    && ok "a lead SNP missing from the comparison model: said so (note, count, warning), never counted as holding" || bad "missing: $(row 4:400:T:C "${TD}/cmp.tsv") $out"
[[ "$(row 5:500:A:C "${TD}/cmp.tsv")" == "NA|no|untested_in_comparison" ]] && ok "NA in the comparison model: untested, does not hold" || bad "untested: $(row 5:500:A:C "${TD}/cmp.tsv")"
grep -qx '## holds_rule=same direction (BETA_TOTAL of the same sign, neither 0) AND P_TOTAL < 0.05 in the comparison model (P = 0.05 does not hold); a lead SNP missing from, untested in, or (survival / binary) untestable in the comparison model does not hold' "${TD}/cmp.tsv" \
    && [[ "$(grep '^## n_\(lead\|holds\|does_not_hold\)=' "${TD}/cmp.tsv" | paste -sd'|' -)" == "## n_lead=5|## n_holds=1|## n_does_not_hold=2" ]] \
    && grep -qx '## covariates_comparison_only=study_group_REDIAL' "${TD}/cmp.tsv" && grep -qx '## covariates_primary_only=none' "${TD}/cmp.tsv" \
    && ok "the header states the rule, the counts and the covariates only the comparison model has (study_group_REDIAL)" || bad "header: $(grep '^##' "${TD}/cmp.tsv")"
out="$("$LC" --p 1e-12 --primary "${TD}/primary.gz" --comparison "${TD}/comparison.gz" --output "${TD}/none.tsv" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && grep -qx '## note=no lead SNP: no variant has P_TOTAL < 1e-12 in the primary model (7 variants with a P_TOTAL); nothing to compare' "${TD}/none.tsv" \
    && grep -qx '## n_lead=0' "${TD}/none.tsv" && [[ "$(grep -vc '^##' "${TD}/none.tsv")" -eq 1 && "$(grep -v '^##' "${TD}/none.tsv")" == ID$'\t'* ]] \
    && ok "no lead SNP: the header, a note saying so and the column header; exit 0" || bad "no leads: rc=$rc $out $(cat "${TD}/none.tsv")"
# --all (decided 30 Nov 2026: every MR-MEGA lead in the table): every primary variant whatever its P, an untested one last
{ zcat "${TD}/primary.gz"; printf 'POOLED\t8\t800\t8:800:A:G\tA\tG\tNA\tNA\tNA\n'; } | gzip > "${TD}/primary_na.gz"
out="$("$LC" --all --primary "${TD}/primary_na.gz" --comparison "${TD}/comparison.gz" --output "${TD}/all.tsv" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && grep -qx '## lead_rule=every variant of the primary model (its VARIANT_INCLUDE list: the MR-MEGA leads), whatever its P (--all)' "${TD}/all.tsv" \
    && [[ "$(grep -v '^##' "${TD}/all.tsv" | awk -F'\t' 'NR > 1 {print $1}' | paste -sd, -)" == "1:100:A:G,2:200:C:T,3:300:G:A,4:400:T:C,5:500:A:C,6:600:A:T,7:700:C:G,8:800:A:G" ]] \
    && [[ "$(row 6:600:A:T "${TD}/all.tsv")" == "yes|no|p_not_below_0.05" && "$(row 8:800:A:G "${TD}/all.tsv")" == "NA|no|untested_in_primary" ]] \
    && grep -qx '## n_lead=8' "${TD}/all.tsv" && grep -qx '## n_untested_in_primary=1' "${TD}/all.tsv" \
    && ok "--all: every primary variant listed whatever its P (8, incl. P = 1e-5 and 0.2), one untested in the primary last, never holding" || bad "--all: rc=$rc $out $(cat "${TD}/all.tsv")"
out="$("$LC" --all --p 1e-5 --primary "${TD}/primary.gz" --comparison "${TD}/comparison.gz" --output "${TD}/x.tsv" 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "--p and --all together" && ok "--all with --p: refused (exit 2)" || bad "--all --p: rc=$rc $out"
grep -q -- '--primary "${PRIMARY_SS}" --all' "${C}/slurm/submit_full_pipeline.sh" && ok "STEP 2 builds the study-cohort table with --all" || bad "STEP 2 does not pass --all"
# SP-3 (1 Dec 2026): for a survival or binary trait ('## model='), a lead whose primary test is untestable (TESTABLE_TOTAL 0)
# is left out, counted and named; one untestable in the comparison model does not hold. A quantitative trait: not filtered
{ printf '## trait=os\n## model=survival\n## covariates=sex,cyto_risk_unfavorable,PC1\n'
  printf 'STRATUM\tCHR\tPOS\tID\tREF\tALT\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\tTESTABLE_TOTAL\n'
  printf 'POOLED\t1\t100\t1:100:A:G\tA\tG\t0.50\t0.08\t1e-8\t1\n'          # holds
  printf 'POOLED\t2\t200\t2:200:C:T\tC\tT\t0.30\t0.06\t1e-7\t0\n'          # untestable in the primary: left out
  printf 'POOLED\t3\t300\t3:300:G:A\tG\tA\t-0.20\t0.04\t2e-6\t1\n'; } > "${TD}/prim_floor.tsv"      # untestable in the comparison
{ printf '## trait=os\n## model=survival\n## covariates=sex,cyto_risk_unfavorable,PC1,study_group_REDIAL\n'
  printf 'ID\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\tTESTABLE_TOTAL\n1:100:A:G\t0.40\t0.09\t0.001\t1\n2:200:C:T\t0.20\t0.07\t0.01\t1\n3:300:G:A\t-0.30\t0.05\t0.001\t0\n'; } > "${TD}/comp_floor.tsv"
out="$("$LC" --primary "${TD}/prim_floor.tsv" --comparison "${TD}/comp_floor.tsv" --output "${TD}/floor.tsv" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(grep -v '^##' "${TD}/floor.tsv" | awk -F'\t' 'NR > 1 {print $1}' | paste -sd, -)" == "1:100:A:G,3:300:G:A" ]] \
    && [[ "$(row 1:100:A:G "${TD}/floor.tsv")" == "yes|yes|holds" && "$(row 3:300:G:A "${TD}/floor.tsv")" == "NA|no|untestable_in_comparison" ]] \
    && grep -qx '## n_excluded_untestable=1' "${TD}/floor.tsv" && grep -qx '## n_untestable_in_comparison=1' "${TD}/floor.tsv" && grep -qx '## n_lead=2' "${TD}/floor.tsv" \
    && grep -q '^## validity_floor=applied (survival trait, decision SP-3): a lead SNP whose primary TESTABLE_TOTAL is 0 is left out' "${TD}/floor.tsv" \
    && has "$out" "Validity floor: 1 lead SNP(s) left out, their primary test untestable (TESTABLE_TOTAL 0): 2:200:C:T" \
    && has "$out" "1 left out as untestable in the primary (the validity floor)" \
    && ok "SP-3 lead_snp_comparison.sh (survival): a lead untestable in the primary (2:200) left out, counted and named; one untestable in the comparison (3:300) listed, does not hold" || bad "comparison floor: rc=$rc $out $(cat "${TD}/floor.tsv")"
sed 's/^## model=survival/## model=quantitative/' "${TD}/prim_floor.tsv" > "${TD}/prim_q.tsv"; sed 's/^## model=survival/## model=quantitative/' "${TD}/comp_floor.tsv" > "${TD}/comp_q.tsv"
out="$("$LC" --primary "${TD}/prim_q.tsv" --comparison "${TD}/comp_q.tsv" --output "${TD}/floor_q.tsv" 2>&1)"; rc=$?
[[ $rc -eq 0 && "$(grep -v '^##' "${TD}/floor_q.tsv" | awk -F'\t' 'NR > 1 {print $1}' | paste -sd, -)" == "1:100:A:G,2:200:C:T,3:300:G:A" ]] \
    && grep -qx '## validity_floor=not applied (model quantitative: the floor concerns survival and binary traits)' "${TD}/floor_q.tsv" && grep -qx '## n_excluded_untestable=0' "${TD}/floor_q.tsv" \
    && [[ "$(row 3:300:G:A "${TD}/floor_q.tsv")" == "yes|yes|holds" ]] \
    && ok "SP-3 lead_snp_comparison.sh (quantitative): the flags are not read; every lead listed (3:300 holds), '## validity_floor=not applied'" || bad "comparison floor q: rc=$rc $out"
grep -qx '## validity_floor=not applied (model unknown: the floor concerns survival and binary traits)' "${TD}/cmp.tsv" \
    && ok "... a table without '## model=' (written before 30 Nov 2026): not applied, and the header says so" || bad "comparison floor unknown: $(grep validity_floor "${TD}/cmp.tsv")"
zcat "${TD}/comparison.gz" | sed 's/^P_TOTAL/P_X/' > "${TD}/nop.tsv"
out="$("$LC" --primary "${TD}/primary.gz" --comparison "${TD}/nop.tsv" --output "${TD}/x.tsv" 2>&1)"; rc=$?
[[ $rc -eq 1 && ! -e "${TD}/x.tsv" ]] && has "$out" "${TD}/nop.tsv lacks column(s) P_TOTAL" && ok "a comparison table without P_TOTAL: exit 1, naming the column, no table" || bad "no P_TOTAL: rc=$rc $out"
zcat "${TD}/comparison.gz" | sed 's/^## trait=os/## trait=efs/' > "${TD}/efs.tsv"
out="$("$LC" --primary "${TD}/primary.gz" --comparison "${TD}/efs.tsv" --output "${TD}/x.tsv" 2>&1)"; rc=$?
[[ $rc -eq 1 ]] && has "$out" "the primary model is trait os" && ok "two traits ('## trait=os' / efs): refused" || bad "trait mismatch: rc=$rc $out"
# the launcher: the reference arm, and the study-cohort arm that reads it
rm -rf "${C:?}/results" "${C:?}/logs"; mkdir -p "${C}/results/mrmega"; printf '# toy\n1:100\n2:100\n23:100\n' > "${C}/results/mrmega/lead_snps.txt"
out="$(cd /tmp && env "${SITE[@]}" ARM=pooled_unadjusted "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && grep -qP '^  STRATA_LIST\tPOOLED\tarm:pooled_unadjusted$' <<< "$out" && grep -qP '^  FACTOR_COVARIATES\tcyto_risk:favorable\tsettings$' <<< "$out" \
    && grep -qP '^  LEAD_SNP_PRIMARY\t\tdefault$' <<< "$out" && ! has "$out" "WARNING" \
    && ok "ARM=pooled_unadjusted: the whole-cohort lead-SNP refit, cyto_risk the only factor (no study_group), no comparison of its own" || bad "reference arm: rc=$rc $(grep -P 'STRATA_LIST|FACTOR_COV|LEAD_SNP|WARNING' <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" ARM=study_cohort TRAITS_LIST=os "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && grep -qP '^  LEAD_SNP_PRIMARY\tpooled_unadjusted\tarm:study_cohort$' <<< "$out" \
    && has "$out" "WARNING: LEAD_SNP_PRIMARY=pooled_unadjusted: ${C}/results/pooled_unadjusted/gwas/os/POOLED.sumstats.gz is missing (launch ARM=pooled_unadjusted first and let its combine jobs finish)" \
    && ok "ARM=study_cohort before the reference has run: the dry run names the missing reference table" || bad "study arm dry: rc=$rc $(grep -P 'LEAD_SNP|WARNING' <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" ARM=study_cohort TRAITS_LIST=os "$L" 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: LEAD_SNP_PRIMARY=pooled_unadjusted: ${C}/results/pooled_unadjusted/gwas/os/POOLED.sumstats.gz is missing" && [[ ! -d "${C}/results/study_cohort" ]] \
    && ok "... and a launch refuses before queuing anything" || bad "study arm launch: rc=$rc $(tail -2 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" LEAD_SNP_PRIMARY=pooled_unadjusted RUN_LABEL=x "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: LEAD_SNP_PRIMARY=pooled_unadjusted compares whole-cohort fits; set STRATA_LIST=POOLED" && ok "LEAD_SNP_PRIMARY on a per-stratum launch: refused" || bad "strata: rc=$rc $(tail -2 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" ARM=study_cohort LEAD_SNP_PRIMARY=study_cohort "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: LEAD_SNP_PRIMARY=study_cohort is this launch's own RUN_LABEL" && ok "LEAD_SNP_PRIMARY naming the launch itself: refused" || bad "self: rc=$rc $(tail -2 <<< "$out")"
# STEP 2 for real (fake Slurm, stub adapter with the total-dose columns: BETA_TOTAL 0.1, P_TOTAL 0.04 on every chromosome)
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1 \
   && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"; then
    mkdir -p "${C}/results/pooled_unadjusted/gwas/os"
    { printf '## covariates=sex,age_at_diagnosis\n'; printf 'STRATUM\tCHR\tPOS\tID\tREF\tALT\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\n'
      printf 'POOLED\t1\t100\t1:100\tA\tG\t0.3\t0.05\t1e-8\nPOOLED\t2\t100\t2:100\tA\tG\t-0.3\t0.05\t1e-7\nPOOLED\t23\t100\t23:100\tA\tG\t0.3\t0.05\t1e-9\nPOOLED\t3\t100\t3:100\tA\tG\t0.3\t0.05\t0.5\n'; } \
        | gzip > "${C}/results/pooled_unadjusted/gwas/os/POOLED.sumstats.gz"
    rm -rf "${FAKE_SLURM_DIR:?}"/*
    out="$(cd /tmp && env "${SITE[@]}" ARM=study_cohort TRAITS_LIST=os FAKE_SBATCH_RUN=1 FAKE_TOTAL=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
    RD="$(ls -d "${C}"/results/study_cohort/run_record/*/ 2>/dev/null | head -1)"; RD="${RD%/}"
    CX="$(awk -F'\t' 'NR > 1 && $1 == "combine" {print $14}' "${RD}/trace.tsv" 2>/dev/null)"
    T2="${C}/results/study_cohort/gwas/os/lead_snp_comparison.tsv"
    [[ $rc -eq 0 && "$CX" == 0 ]] && [[ "$(row 1:100 "$T2")|$(row 2:100 "$T2")|$(row 23:100 "$T2")|$(row 3:100 "$T2")" == "yes|yes|holds|no|no|opposite_direction|NA|no|missing_from_comparison|yes|yes|holds" ]] \
        && grep -qx "## primary=${C}/results/pooled_unadjusted/gwas/os/POOLED.sumstats.gz" "$T2" && grep -qx "## comparison=${C}/results/study_cohort/gwas/os/POOLED.sumstats.gz" "$T2" \
        && grep -qx '## n_lead=4' "$T2" && grep -qx '## n_untested_in_primary=0' "$T2" && grep -q 'lead_snp_primary=pooled_unadjusted .*results/pooled_unadjusted/gwas/os/POOLED.sumstats.gz=' \
               <<< "$(awk -F'\t' 'NR > 1 && $1 == "combine" {print $10, $11}' "${RD}/trace.tsv")" \
        && ok "ARM=study_cohort once the reference exists: STEP 2 writes results/study_cohort/gwas/os/lead_snp_comparison.tsv with --all (every reference variant, 3:100 at P = 0.5 included: holds, opposite, missing), the reference an input of the combine row" \
        || bad "STEP 2 comparison: rc=$rc CX=$CX $(cat "$T2" 2>&1 | tail -4) $(tail -3 "${C}"/logs/combine_os_*.out 2>/dev/null)"
else
    echo "  (real R with data.table and optparse, or real .rds files in the stub bundle, not available: the STEP 2 end-to-end check skipped)"
fi
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"

# ============================================================================
section "CP-28: submit_gwas_array.sh reads data/tractor/<stratum>/ancestries.txt"
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && grep -q -- '--ancestries EUR ' <<< "$(grep '^\[DRY-RUN\]' <<< "$out")" && ok "ancestries.txt 'EUR': prints --ancestries EUR" || bad "EUR: rc=$rc $out"
out="$(cd /tmp && DRY_RUN=1 SLURM_ARRAY_TASK_ID=5 bash "$G" AAC mrd binary 2>&1)"
grep -q -- '--ancestries AFR,EUR .*--chromosome 5 ' <<< "$(grep '^\[DRY-RUN\]' <<< "$out")" && ok "two labels, one per line: --ancestries AFR,EUR (chr from the task id)" || bad "AAC: $out"
mv "${C}/data/tractor/LAT1/ancestries.txt" "${W}/anc.away"
out="$(cd /tmp && DRY_RUN=1 bash "$G" LAT1 os survival 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "${C}/data/tractor/LAT1/ancestries.txt does not exist" && ok "without the file: exits non-zero naming it" || bad "absent: rc=$rc $out"
mv "${W}/anc.away" "${C}/data/tractor/LAT1/ancestries.txt"
mv "${C}/data/tractor/AMR/ancestries.txt" "${W}/anc.away"
out="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"
has "$out" "WARNING: missing ${C}/data/tractor/AMR/ancestries.txt" && ok "launcher dry run warns about the missing file" || bad "launcher warning"
out="$(cd /tmp && env "${SITE[@]}" "$L" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "REFUSED: missing ${C}/data/tractor/AMR/ancestries.txt" && ok "launcher refuses a real launch without it" || bad "launcher refusal: rc=$rc"
mv "${W}/anc.away" "${C}/data/tractor/AMR/ancestries.txt"
rm -rf "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && DRY_RUN=1 MAC_MIN=30 MIN_STRATUM_N=50 bash "$G" EUR os survival 2>&1)"
grep -q -- '--min_stratum_n 50 .*--mac_min 30 ' <<< "$(grep '^\[DRY-RUN\]' <<< "$out")" && ok "MAC_MIN and MIN_STRATUM_N reach the adapter" || bad "switches: $out"
# 30 Nov 2026: a one-ancestry stratum without REF_ANCESTRY takes its own label as the reference; two or
# more without it are refused, the message naming the undecided choice
mkdir -p "${C}/data/tractor/TK1" "${C}/data/tractor/TK2"; printf 'AFR\n' > "${C}/data/tractor/TK1/ancestries.txt"; printf 'AFR\nAMR\n' > "${C}/data/tractor/TK2/ancestries.txt"
out="$(cd /tmp && DRY_RUN=1 bash "$G" TK1 os survival 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && grep -q -- '--ancestries AFR --ref_ancestry AFR ' <<< "$(grep '^\[DRY-RUN\]' <<< "$out")" \
    && has "$out" "Reference ancestry: AFR (the stratum's one ancestry; REF_ANCESTRY=EUR is not in ${C}/data/tractor/TK1/ancestries.txt)" \
    && ok "k = 1 stratum (AFR) without REF_ANCESTRY=EUR: runs with --ref_ancestry AFR, saying so" || bad "k=1 ref: rc=$rc $(tail -2 <<< "$out")"
out="$(cd /tmp && DRY_RUN=1 bash "$G" TK2 os survival 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "lists AFR,AMR, without the reference ancestry EUR: the reference ancestry for strata without EUR is not decided" \
    && ok "k = 2 stratum (AFR,AMR) without EUR: still refused, the message naming the open decision" || bad "k=2 ref: rc=$rc $out"
rm -rf "${C:?}/data/tractor/TK1" "${C:?}/data/tractor/TK2"
# 30 Nov 2026: an explicit KINSHIP that is missing stops the task (a dry run warns); the task runs
# single-threaded BLAS in each forked worker
out="$(cd /tmp && DRY_RUN=1 KINSHIP=/nonexistent/grm.rds bash "$G" EUR mrd binary 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "WARNING: KINSHIP=/nonexistent/grm.rds is missing or unreadable (a task would stop)" && ok "dry run, KINSHIP missing: warns" || bad "kinship dry: rc=$rc $out"
printf 'sample_id\n' > "${W}/ph_kin.tsv"
out="$(cd "$C" && SLURM_ARRAY_TASK_ID=3 SLURM_CPUS_PER_TASK=16 PHENO="${W}/ph_kin.tsv" KINSHIP="${W}/no_grm.rds" bash "$G" EUR mrd binary 2>&1)"; rc=$?
[[ $rc -eq 1 ]] && has "$out" "ERROR: KINSHIP=${W}/no_grm.rds is missing or unreadable" && ! has "$out" "stub Rscript" \
    && ok "a task with KINSHIP set to a missing file: exit 1 before the adapter runs (no silent fit without the GRM)" || bad "kinship task: rc=$rc $(tail -3 <<< "$out")"
has "$out" "BLAS / OpenMP: 1 thread per process (16 forked worker(s) share the 16 CPUs)" \
    && [[ "$(bash -c 'source "$1/bin/slurm_utils.sh" >/dev/null; SLURM_CPUS_PER_TASK=16 set_thread_env >/dev/null; single_threaded_math_libs 16 >/dev/null; echo "$OMP_NUM_THREADS $OPENBLAS_NUM_THREADS $MKL_NUM_THREADS $MC_CORES"' _ "$C")" == "1 1 1 16" ]] \
    && ok "GWAS task: BLAS / OpenMP threads 1 per forked worker (OMP, OpenBLAS, MKL = 1; MC_CORES 16)" || bad "blas threads: $(grep -i blas <<< "$out")"
rm -rf "${C:?}/results"
check "shell/README.md says 'debug-only, not the execution path'" grep -q "debug-only, not the execution path" "$REPO/shell/README.md"
for f in "$REPO"/shell/*.sh; do check "$(basename "$f"): one-line DEBUG-ONLY header" bash -c "sed -n 2p '$f' | grep -q '^# DEBUG-ONLY, not the execution path'"; done

# ============================================================================
section "B-03 / B-05: one default per switch, in RR_SWITCHES; scripts read it with rr_default"
out="$(bash -c 'source "$1/bin/run_record.sh"; printf "%s\n" "${RR_SWITCHES[@]}"' _ "$C" | while IFS='|' read -r name def _; do
    [[ "$def" == "@job" ]] && continue
    grep -rhoE "\\\$\{${name}:?-[^}]*\}" "$C/slurm/" "$C/bin/slurm_utils.sh" | sort -u | while read -r m; do
        got="${m#*-}"; got="${got%\}}"
        [[ "$got" == "\$(rr_default ${name})" || ( -z "$got" && -z "$def" ) ]] || echo "${name}: script default '${got}' instead of \$(rr_default ${name})"
    done
done)"
[[ -z "$out" ]] && ok "no script carries its own default for a switch: every \${NAME:-...} is \$(rr_default NAME)" || bad "literal defaults: $out"
out="$(bash -c 'source "$1/bin/run_record.sh"; printf "%s\n" "${RR_SWITCHES[@]}"' _ "$C" | awk -F'|' 'NF != 4 || $4 == "" {print $1}')"
[[ -z "$out" ]] && ok "every RR_SWITCHES entry has a domain (NAME|DEFAULT|what|DOMAIN)" || bad "no domain: $out"

section "MIN_STRATUM_N = 50 (decided 10 Nov 2026); MAC_MIN stays 10, marked open"
check "RR_SWITCHES: MIN_STRATUM_N default 50" grep -q '"MIN_STRATUM_N|50|' "$REPO/bin/run_record.sh"
check "RR_SWITCHES: MAC_MIN default 10, noted as open against the contract's 20" grep -q '"MAC_MIN|10|.*open: the contract says 20' "$REPO/bin/run_record.sh"
check "adapter --min_stratum_n default 50" grep -q 'min_stratum_n"), type = "integer", default = 50' "$REPO/bin/tractor_genesis_adapter.R"
check "GxG --min_stratum_n default 50" grep -q '"--min_stratum_n", type = "integer", default = 50' "$REPO/bin/run_gxg_interaction.R"
check "ancestry_config.R MIN_STRATUM_N <- 50" grep -q '^MIN_STRATUM_N <- 50' "$REPO/bin/ancestry_config.R"
check "nextflow.config min_stratum_n = 50" grep -qE '^ +min_stratum_n += 50 ' "$REPO/nextflow.config"
check "contract and ENV_MRMEGA name the same floor (50)" bash -c "grep -q 'floor: 50 per stratum' '$REPO/docs/HANDOFF_CONTRACT.md' && grep -q 'floor (50, the same as .MIN_STRATUM_N' '$REPO/docs/ENV_MRMEGA.md'"
out="$(awk '/source\(opt\$ancestry_config\)/ {s = NR} /^MIN_STRATUM_N <- opt\$min_stratum_n/ {a = NR} END {print (a > s && s > 0) ? "after" : "before"}' "$REPO/bin/run_gxg_interaction.R")"
[[ "$out" == after ]] && ok "GxG: --min_stratum_n is applied after ancestry_config.R, so the option wins" || bad "GxG: ancestry_config.R overrides --min_stratum_n"

section "B-03: a real launch (fake sbatch, jobs not run)"
rm -rf "${FAKE_SLURM_DIR:?}"/*
out="$(cd /tmp && env "${SITE[@]}" "$L" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ok "launch exits 0" || bad "launch: rc=$rc $(tail -5 <<< "$out")"
RUN1="$(ls -d "${C}"/results/run_record/*/ 2>/dev/null | head -1)"; RUN1="${RUN1%/}"
[[ -n "$RUN1" && "$(basename "$RUN1")" =~ ^[0-9]{8}-[0-9]{4}_[0-9a-z]+_1$ ]] && ok "run directory $(basename "$RUN1") (date-minute, git sha, suffix)" || bad "run dir: '$RUN1'"
for f in params.tsv run_info.tsv jobs.tsv; do check "${f} written at launch" test -s "${RUN1}/${f}"; done
check "params.tsv: MIN_STRATUM_N 50 (settings: config/gwas_settings.txt)" grep -qP '^MIN_STRATUM_N\t50\tsettings$' "${RUN1}/params.tsv"
n_sb="$(wc -l < "${FAKE_SLURM_DIR}/sbatch.log")"
[[ "$(tail -n +2 "${RUN1}/jobs.tsv" | wc -l)" -eq $((n_sb - 1)) ]] && ok "jobs.tsv lists the $((n_sb - 1)) jobs finalise reports on" || bad "jobs.tsv rows"
grep -qP "^finalise_job\\t$(tail -1 "${FAKE_SLURM_DIR}/sbatch.log" | sed 's/^id=\([0-9]*\).*/\1/')\$" "${RUN1}/run_info.tsv" && ok "run_info.tsv names the finalise job" || bad "finalise_job in run_info"
[[ "$(grep -c -- '--partition=testpart --account=testacct' "${FAKE_SLURM_DIR}/sbatch.log")" -eq "$n_sb" ]] && ok "every real sbatch call carries partition and account" || bad "sbatch.log site args"
last="$(tail -1 "${FAKE_SLURM_DIR}/sbatch.log")"
ids="$(awk '{sub(/^id=/, "", $1); print $1}' "${FAKE_SLURM_DIR}/sbatch.log" | head -n -1 | paste -sd: -)"
has "$last" "--dependency=afterany:${ids} " && has "$last" "run_record_finalize.sh ${RUN1}" && ok "finalise submitted last, afterany on all ${n_sb} - 1 others" || bad "finalise: $last"
heredocs=0; badh=""
for j in "${FAKE_SLURM_DIR}"/jobs/*.sh; do
    head -1 "$j" | grep -q '^#!/bin/bash' || continue
    grep -q '^SCRIPT_DIR="${GWAS_REPO}"$' "$j" || continue      # the launcher's heredoc jobs
    heredocs=$((heredocs + 1))
    bash -n "$j" 2>/dev/null || badh+=" $(basename "$j"):syntax"
    a="$(grep -n 'activate_env.sh' "$j" | head -1 | cut -d: -f1)"; r="$(grep -n '^Rscript' "$j" | head -1 | cut -d: -f1)"
    [[ -z "$r" || ( -n "$a" && "$a" -lt "$r" ) ]] || badh+=" $(basename "$j"):activate-after-Rscript"
    grep -q 'partition=normal\|output=logs/' "$j" && badh+=" $(basename "$j"):site-path"
done
[[ $heredocs -gt 0 && -z "$badh" ]] && ok "the ${heredocs} heredoc job scripts sbatch received: valid bash, activate before Rscript" || bad "heredoc jobs (${heredocs}):${badh}"

section "B-03: a second launch with MAC_MIN=30"
before="$(cd "$RUN1" && find . -type f -exec md5sum {} + | sort)"
out="$(cd /tmp && env "${SITE[@]}" MAC_MIN=30 "$L" 2>&1)"; rc=$?
RUN2="$(ls -d "${C}"/results/run_record/*/ | sort | tail -1)"; RUN2="${RUN2%/}"
[[ $rc -eq 0 && "$RUN2" != "$RUN1" ]] && ok "new run directory $(basename "$RUN2")" || bad "second launch: rc=$rc $RUN2"
d="$(diff "${RUN1}/params.tsv" "${RUN2}/params.tsv" | grep '^[<>]')"
[[ "$(wc -l <<< "$d")" -eq 2 ]] && has "$d" $'< MAC_MIN\t10\tsettings' && has "$d" $'> MAC_MIN\t30\tenvironment' \
    && ok "params.tsv differs in exactly one row: MAC_MIN 10 (settings) -> 30 (environment)" || bad "params diff: $d"
after="$(cd "$RUN1" && find . -type f -exec md5sum {} + | sort)"
[[ "$before" == "$after" ]] && ok "the first run directory is untouched" || bad "first run directory changed"
has "$out" "Switches you set: MAC_MIN=30" && ok "the launch log names the switch you set" || bad "launch log switches"

section "B-03: two launches in the same minute on the same commit do not collide"
out="$(bash -c 'source "$1/bin/run_record.sh"; rr_claim_run_dir "$2" 20990101-0000; rr_claim_run_dir "$2" 20990101-0000' _ "$C" "${W}/claim" 2>&1)"
a="$(sed -n 1p <<< "$out")"; b="$(sed -n 2p <<< "$out")"
[[ "$a" == 20990101-0000_*_1 && "$b" == 20990101-0000_*_2 && -d "${W}/claim/$a" && -d "${W}/claim/$b" ]] && ok "same stamp twice: ${a} then ${b}" || bad "claim: $out"

section "B-03: two stub jobs through the run record (tests/run_record_selftest.sh, jobs run by the fake sbatch)"
rm -rf "${FAKE_SLURM_DIR:?}"/*
out="$(cd "$C" && env "${SITE[@]}" FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 bash tests/run_record_selftest.sh 2>&1)"; rc=$?
SELF="$(sed -n 's/^run directory: //p' <<< "$out")"
[[ $rc -eq 0 && -s "${SELF}/trace.tsv" ]] && ok "self-test ran; trace.tsv written by the finalise job" || bad "self-test: rc=$rc $out"
T="${SELF}/trace.tsv"
[[ "$(tail -n +2 "$T" | wc -l)" -eq 2 ]] && ok "trace.tsv has two rows" || bad "rows: $(cat "$T")"
col() { awk -F'\t' -v c="$1" 'NR == 1 {for (i = 1; i <= NF; i++) if ($i == c) k = i; next} {print $k}' "$T" | paste -sd' ' -; }
[[ "$(col exit_status)" == "0 3" || "$(col exit_status)" == "3 0" ]] && ok "exit status recorded: $(col exit_status)" || bad "exit_status: $(col exit_status)"
[[ "$(col env)" == "gwas-py gwas-py" ]] && ok "env recorded: gwas-py" || bad "env: $(col env)"
sha="$(awk -F'\t' '$1 == "gwas-py" {print $3}' "$REPO/envs.tsv")"
[[ "$(col yml_sha256)" == "${sha} ${sha}" ]] && ok "yml sha256 from envs.tsv on both rows" || bad "yml_sha256: $(col yml_sha256)"
[[ "$(col max_rss)" == "2048K 2048K" ]] && ok "MaxRSS from sacct on both rows" || bad "max_rss: $(col max_rss)"
[[ "$(col script_sha256 | awk '{print length($1)}')" -eq 64 ]] && ok "script sha256 recorded" || bad "script_sha256: $(col script_sha256)"
has "$(col inputs_md5)" "envs.tsv=$(md5sum "${C}/envs.tsv" | cut -d' ' -f1)" && ok "input md5 recorded" || bad "inputs_md5: $(col inputs_md5)"
[[ "$(col n_tested)" == "NA NA" && "$(col task_status)" == "NA NA" ]] && ok "no counts file for a stub step: n_* and task_status NA" || bad "n_tested: $(col n_tested)"
grep -q '| stub | 2 | 1 | 1 | 0 | 0 |' "${SELF}/summary.md" && ok "summary.md: stub step, 2 tasks, 1 ok, 1 non-zero" || bad "summary: $(cat "${SELF}/summary.md")"
out2="$(cd "$C" && env "${SITE[@]}" MAC_MIN=30 FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 bash tests/run_record_selftest.sh 2>&1)"
SELF2="$(sed -n 's/^run directory: //p' <<< "$out2")"
d="$(diff "${SELF}/params.tsv" "${SELF2}/params.tsv" | grep -c '^[<>]')"
[[ "$SELF2" != "$SELF" && "$d" -eq 2 ]] && ok "self-test again with MAC_MIN=30: new directory, params.tsv differs in one row" || bad "self-test 2: $SELF2 d=$d"

section "B-03: failures that happen before the analysis still leave a row"
rm -rf "${FAKE_SLURM_DIR:?}"/*; mkdir -p "${W}/rr_fail/trace.d"
mv "${W}/envs/gwas-py" "${W}/gwas-py.away"
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" GWAS_RUN_DIR="${W}/rr_fail" FAKE_SBATCH_RUN=1 \
        sbatch --parsable --output="${W}/rr_fail.out" tests/stub_step.sh 0 2>&1)"
mv "${W}/gwas-py.away" "${W}/envs/gwas-py"
row="$(cat "${W}"/rr_fail/trace.d/stub.*.tsv 2>/dev/null)"
[[ "$(cut -f14 <<< "$row")" == 1 && "$(cut -f7 <<< "$row")" == none ]] && ok "env missing: the task's row says exit 1, env none" || bad "activation failure row: $row"
mkdir -p "${W}/rr_term/trace.d"
GWAS_RUN_DIR="${W}/rr_term" SLURM_JOB_ID=4242 bash -c 'source "$1/bin/slurm_utils.sh"; rr_begin term_test; sleep 5 & wait $!' _ "$C" >/dev/null 2>&1 &
tp=$!; for _ in 1 2 3 4 5 6 7 8 9 10; do [[ -s "${W}/rr_term/trace.d/term_test.4242.tsv" ]] && break; sleep 0.2; done
kill -TERM "$tp"; wait "$tp" 2>/dev/null
[[ "$(cut -f14 "${W}/rr_term/trace.d/term_test.4242.tsv")" == 143 ]] && ok "SIGTERM (time limit, scancel): the row says exit 143" || bad "SIGTERM row: $(cat "${W}/rr_term/trace.d/term_test.4242.tsv")"
# A job the launcher submitted: task 1 ran and wrote a row, task 2 died before rr_begin, tasks 3-22
# were cancelled while pending. Finalise lists all three kinds.
mkdir -p "${W}/rr_sacct/trace.d"
printf 'label\tjob_id\nGWAS X\t9001\n' > "${W}/rr_sacct/jobs.tsv"
printf 'gwas\t9001_1\t9100\t9001\t1\thost\tgwas-r\tabc\tdef\targs\tNA\tt0\tt1\t0\tNA\tNA\tNA\tNA\n' > "${W}/rr_sacct/trace.d/gwas.9001_1.tsv"
printf '9001_1|COMPLETED|0:0||00:01:00\n9001_1.batch|COMPLETED|0:0|1024K|00:01:00\n9001_2|OUT_OF_MEMORY|0:9||00:00:30\n9001_[3-22]|CANCELLED by 0|0:0||00:00:00\n' > "${FAKE_SLURM_DIR}/sacct.db"
RR_SACCT_WAIT=0 bash "${C}/bin/run_record_finalize.sh" "${W}/rr_sacct" >/dev/null 2>&1
T="${W}/rr_sacct/trace.tsv"
awk -F'\t' 'NR > 1 && $2 == "9001_1" && $14 == "0" && $20 == "1024K"' "$T" | grep -q . && ok "the task that ran: exit 0 from the task, MaxRSS from sacct" || bad "ran: $(cat "$T")"
awk -F'\t' 'NR > 1 && $2 == "9001_2" && $14 == "137" && $19 == "OUT_OF_MEMORY" && $22 == "sacct"' "$T" | grep -q . && ok "the task killed before rr_begin: exit 137 (signal 9) from sacct" || bad "oom: $(cat "$T")"
awk -F'\t' 'NR > 1 && $2 == "9001_[3-22]" && $14 == "" && $19 ~ /^CANCELLED/' "$T" | grep -q . && ok "the cancelled tasks: listed, no exit status, state CANCELLED" || bad "cancelled: $(cat "$T")"

section "B-03: end to end, one stratum x one trait, every job run by the fake sbatch"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
E2E="$(ls -d "${C}"/results/run_record/*/ 2>/dev/null | head -1)"; E2E="${E2E%/}"
T="${E2E}/trace.tsv"
[[ $rc -eq 0 && -s "$T" ]] && ok "launch ran PC-AiR, the unrelated set (os is a survival trait), 22 GWAS tasks, combine and finalise" || bad "e2e: rc=$rc $(tail -5 <<< "$out")"
steps="$(awk -F'\t' 'NR > 1 {n[$1]++} END {for (s in n) printf "%s=%d ", s, n[s]}' "$T" | tr ' ' '\n' | sort | paste -sd' ' -)"
[[ "$steps" == "combine=1 gwas=22 pcair=1 unrelated_set=1" ]] && ok "trace rows per step: ${steps}" || bad "steps: ${steps}"
[[ "$(awk -F'\t' 'NR > 1 && $14 != "0"' "$T" | wc -l)" -eq 0 ]] && ok "every task exit 0, recorded by the task itself" || bad "exits: $(awk -F'\t' 'NR>1{print $1, $14}' "$T" | sort | uniq -c)"
grep -q -- '--ancestries EUR .*--mac_min 10 ' <<< "$(awk -F'\t' 'NR > 1 && $1 == "gwas" {print $10}' "$T")" && ok "gwas rows carry the adapter command line" || bad "gwas args"
grep -q 'ERROR: cannot find the repo' "${C}"/logs/*.out 2>/dev/null && bad "a job could not find the repo from the spool copy" || ok "every job found the repo while running from a spool copy"
[[ "$(grep -l 'activate_env: gwas-r' "${C}"/logs/gwas_os_EUR_*.out 2>/dev/null | wc -l)" -eq 22 ]] && ok "all 22 GWAS tasks activated gwas-r" || bad "activation in GWAS logs"

section "CP-02: one script submitted by hand (no launcher, no GWAS_REPO)"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"; mkdir -p "${C}/logs"
out="$(cd "$C" && env "${SITE[@]}" FAKE_SBATCH_RUN=1 sbatch --parsable --partition=testpart --account=testacct \
        --output="${C}/logs/pcair_%j.out" slurm/submit_pcair.sh 2>&1)"
jid="$(tail -1 <<< "$out")"
grep -q 'structure ingested from bundle\|stub Rscript: .*ingest_structure.R' "${C}/logs/pcair_${jid}.out" 2>/dev/null \
    && ok "from the repo root: the job finds the repo through SLURM_SUBMIT_DIR and runs" || bad "direct submit: $(cat "${C}/logs/pcair_${jid}.out" 2>&1 | tail -3)"
ls "${C}/results/run_record/direct_${jid}/trace.d/"pcair.*.tsv >/dev/null 2>&1 && ok "its trace row goes to results/run_record/direct_${jid}/" || bad "direct trace row"
out="$(cd /tmp && env "${SITE[@]}" FAKE_SBATCH_RUN=1 sbatch --parsable --output="${W}/pcair_elsewhere.out" "${C}/slurm/submit_pcair.sh" 2>&1)"
grep -q 'cannot find the repo' "${W}/pcair_elsewhere.out" && ok "from another directory: stops with 'cannot find the repo'" || bad "elsewhere: $(cat "${W}/pcair_elsewhere.out")"

# ============================================================================
section "Adapter: --stratum, --min_stratum_n, no positional Tractor files (bin/tractor_io.R)"
if command -v Rscript >/dev/null 2>&1 && Rscript -e 'quit(status = !requireNamespace("data.table", quietly = TRUE))' >/dev/null 2>&1; then
    out="$(Rscript "$REPO/tests/test_tractor_io.R" "$REPO" 2>&1)"; rc=$?
    while IFS= read -r line; do
        case "$line" in "ok   "*) ok "tractor_io.R: ${line#ok   }" ;; "FAIL "*) bad "tractor_io.R: ${line#FAIL }" ;; esac
    done <<< "$out"
    [[ $rc -eq 0 ]] || bad "tests/test_tractor_io.R exited $rc: $(tail -3 <<< "$out")"
    out="$(Rscript -e 'for (f in commandArgs(TRUE)) invisible(parse(f)); cat("parsed\n")' \
           "$REPO"/bin/tractor_genesis_adapter.R "$REPO"/bin/calculate_prs_admixed.R "$REPO"/bin/run_gxg_interaction.R "$REPO"/bin/tractor_io.R \
           "$REPO"/bin/tractor_model.R "$REPO"/bin/sumstats_io.R "$REPO"/bin/qc_assert.R "$REPO"/bin/run_colocalization.R "$REPO"/bin/estimate_heritability.R \
           "$REPO"/bin/harmonize_qtl.R "$REPO"/bin/create_qq_plot.R "$REPO"/bin/create_manhattan_plot.R "$REPO"/bin/unrelated_set.R "$REPO"/bin/meta_analyze_strata.R \
           "$REPO"/bin/sumstats_utils.R "$REPO"/bin/create_regional_plots.R 2>&1)"
    has "$out" parsed && ok "the changed R scripts parse" || bad "R parse: $out"
else
    echo "  (R with data.table not available here: tractor_io.R checks skipped)"
fi
A="$REPO/bin/tractor_genesis_adapter.R"
grep -q 'anc_code' "$A" && bad "adapter still derives a file number from the position in --ancestries" || ok "adapter: no file number taken from the position in --ancestries"
grep -q 'source(file.path(.adapter_dir, "tractor_io.R"))' "$A" && ok "adapter sources bin/tractor_io.R" || bad "adapter does not source tractor_io.R"
grep -q 'check_stratum_membership(opt$stratum, tractor_ids, opt$strata_file, pheno)' "$A" && ok "adapter: --stratum checked against the Tractor files' samples" || bad "adapter: no stratum check"
grep -q 'if (n_null < opt$min_stratum_n)' "$A" && grep -q 'quit(save = "no", status = 0)' "$A" && ok "adapter: below --min_stratum_n, skip with exit 0" || bad "adapter: no min_stratum_n gate"
grep -q 'r <- test_chunk(ch, null_ops, ancestries, ref_anc, opt$mac_min, opt$stratum, assoc_opts)' "$A" && grep -q 'if (!is.null(stratum)) row$STRATUM <- stratum' "${A%/*}/tractor_model.R" \
    && ok "adapter: outputs labelled with a STRATUM column (the first; result_row in bin/tractor_model.R)" || bad "adapter: no STRATUM label"
grep -q 'write_run_counts(opt$output_prefix, run_counts)' "$A" && ok "adapter: writes <output_prefix>.run_counts.tsv" || bad "adapter: no counts file"
grep -q '".ancdose.", k' "$REPO/bin/calculate_prs_admixed.R" && bad "PRS still reads Tractor files by position" || ok "PRS LA partial: no file number from the position either"
for m in modules/local/tractor_genesis_adapter/main.nf modules/local/prs_admixed/main.nf; do
    grep -q -- '--ancestry_index_map ancestry_index_map.tsv' "$REPO/$m" && ok "${m}: passes its declared order as an explicit index map" || bad "${m}: no index map"
done
grep -q 'EUR,AFR,AMR' "$REPO/slurm/submit_gxg_array.sh" "$REPO/slurm/submit_prs_array.sh" && bad "GxG/PRS still hard-code EUR,AFR,AMR" || ok "GxG and PRS no longer hard-code EUR,AFR,AMR"
grep -q '^TRAITS=' "$REPO/bin/slurm_utils.sh" && bad "slurm_utils.sh still sets TRAITS" || ok "slurm_utils.sh no longer sets or exports TRAITS"

section "GWAS array: strata file and index map reach the adapter when present"
out="$(cd /tmp && DRY_RUN=1 STRATA_FILE=/nonexistent/strata.tsv bash "$G" EUR os survival 2>&1)"
has "$out" "/nonexistent/strata.tsv not found" && ! grep -q -- '--strata_file' <<< "$(grep '^\[DRY-RUN\]' <<< "$out")" && ok "no strata file: not passed, and the log says the check falls back" || bad "no strata file: $out"
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1 | grep '^\[DRY-RUN\]')"
has "$out" "--strata_file ${C}/data/handoff/ancestry/strata.tsv" && has "$out" "--ancestry_index_map ${C}/data/handoff/local_ancestry/flare_index_map.tsv" && has "$out" "--min_stratum_n 50 " \
    && ok "the bundle's strata.tsv and flare_index_map.tsv (HANDOFF_DIR) and MIN_STRATUM_N 50 passed" || bad "args: $out"

section "CP-07: step 0 ingests the bundle's structure (no PC-AiR); refuses rather than recomputes"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("data.table", quietly = TRUE))' >/dev/null 2>&1 \
   && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"; then
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"; mkdir -p "${C}/logs"
    pcair() { (cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" FAKE_SBATCH_RUN=1 "$@" sbatch --parsable --output="${C}/logs/pcair_%j.out" slurm/submit_pcair.sh 2>&1 | head -1); }
    jid="$(pcair)"; lg="${C}/logs/pcair_${jid}.out"
    grep -q "structure ingested from bundle" "$lg" && ! grep -q "genesis_pcair_pcrelate" "$lg" && grep -q "^${jid}|COMPLETED|0:0" "${FAKE_SLURM_DIR}/sacct.db" \
        && ok "exit 0, logs 'structure ingested from bundle', PC-AiR not run" || bad "ingest: $(tail -5 "$lg")"
    grep -q "dimnames == .fam IID" "$lg" && ok "GRM and kinship dimnames checked against the .fam IIDs" || bad "dimnames check: $(grep -i dimnames "$lg")"
    for S in AFR AMR EUR MIX; do [[ -s "${C}/results/pcair/${S}.phenotypes.with_pcs.tsv" && -s "${C}/results/strata/${S}.samples.txt" ]] || bad "no ${S} outputs"; done
    eur_h="$(head -1 "${C}/results/pcair/EUR.phenotypes.with_pcs.tsv")"; coh_h="$(head -1 "${C}/results/pcair/cohort.phenotypes.with_pcs.tsv")"
    [[ "$eur_h" == *$'\tPC1\tPC2\tPC3\tPC4\tPC5' && "$coh_h" == *$'\tPC1\tPC2\tPC3\tPC4\tPC5\tPC6' && "$(wc -l < "${C}/results/pcair/EUR.phenotypes.with_pcs.tsv")" -eq 4 ]] \
        && ok "per stratum: its members (EUR: 3) with its own within-stratum PCs; cohort PCs for POOLED" || bad "with_pcs: $eur_h / $coh_h"
    [[ "$(cat "${C}/results/strata/EUR.samples.txt" | paste -sd, -)" == "S001,S002,S003" ]] && ok "results/strata/<S>.samples.txt from strata.tsv" || bad "samples.txt"
    [[ "$(readlink "${C}/results/pcair/cohort.pcrelate.grm.rds")" == "${C}/data/handoff/structure/cohort.pcrelate.grm.rds" ]] \
        && ok "the GRM is the shipped file, linked unchanged (the adapter's --kinship)" || bad "grm link: $(ls -l "${C}/results/pcair/")"
    out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR mrd binary 2>&1 | grep '^\[DRY-RUN\]')"
    o2="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1 | grep '^\[DRY-RUN\]')"
    has "$out" "--phenotype ${C}/results/pcair/EUR.phenotypes.with_pcs.tsv" && has "$out" "--kinship ${C}/results/pcair/cohort.pcrelate.grm.rds" \
        && has "$o2" "--unrelated_kinship ${C}/results/pcair/cohort.pcrelate.kinship.rds" && has "$o2" "--kinship ${C}/results/pcair/cohort.pcrelate.grm.rds" \
        && ok "GWAS EUR task: within-stratum phenotype and the shipped GRM (binary); a survival task (auto) the shipped kinship, for its unrelated set, and the GRM, should step 1a choose the frailty model" || bad "gwas inputs: $out / $o2"
    out="$(cd /tmp && DRY_RUN=1 bash "$G" POOLED os survival 2>&1)"   # POOLED has no ancestries.txt in the fixture; only check the phenotype choice
    has "$out" "Phenotype: ${C}/results/pcair/cohort.phenotypes.with_pcs.tsv" && ok "POOLED task: cohort PCs" || bad "pooled pheno: $(grep Phenotype <<< "$out")"
    mv "${C}/data/handoff/structure/strata/AMR.pcair.pcs.tsv" "${W}/AMR.away"
    jid="$(pcair)"; lg="${C}/logs/pcair_${jid}.out"
    grep -q "REFUSED: structure ingest: missing or empty .*structure/strata/AMR.pcair.pcs.tsv" "$lg" && grep -q "^${jid}|FAILED|2:0" "${FAKE_SLURM_DIR}/sacct.db" \
        && ok "a stratum without its PC file: refused, naming the file" || bad "missing stratum PCs: $(tail -3 "$lg")"
    mv "${W}/AMR.away" "${C}/data/handoff/structure/strata/AMR.pcair.pcs.tsv"
    mv "${C}/data/handoff/structure" "${W}/structure.away"
    jid="$(pcair)"; lg="${C}/logs/pcair_${jid}.out"
    grep -q "REFUSED: structure ingest: missing or empty .*structure/cohort.pcair.pcs.tsv" "$lg" && ! grep -q "genesis_pcair_pcrelate" "$lg" \
        && ok "structure/ removed: refused, naming the file, nothing recomputed" || bad "no structure: $(tail -3 "$lg")"
    out="$(cd /tmp && env "${SITE[@]}" "$L" 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "REFUSED: missing ${C}/data/handoff/structure/cohort.pcair.pcs.tsv" && ok "the launcher refuses before queuing, too" || bad "launcher: rc=$rc"
    mv "${W}/structure.away" "${C}/data/handoff/structure"
    cp "${C}/data/handoff/structure/cohort.pcrelate.grm.rds" "${W}/grm.keep"
    "${REAL_RSCRIPT}" -e 'm <- readRDS(commandArgs(TRUE)[1]); dimnames(m) <- list(paste0("X", rownames(m)), paste0("X", colnames(m))); saveRDS(m, commandArgs(TRUE)[1])' "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"
    jid="$(pcair)"; lg="${C}/logs/pcair_${jid}.out"
    grep -q "dimnames are not the .fam IIDs" "$lg" && ok "a GRM keyed by other IDs: refused" || bad "grm dimnames: $(tail -3 "$lg")"
    cp "${W}/grm.keep" "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"
    out="$(cd /tmp && env "${SITE[@]}" STRUCTURE_SOURCE=compute "$L" --dry-run 2>&1)"
    has "$out" "STEP 0: Submitting structure (compute: PC-AiR / PC-Relate)" && ok "STRUCTURE_SOURCE=compute runs the comparator instead, only when asked" || bad "compute: $(grep 'STEP 0' <<< "$out")"
    out="$(cd /tmp && env "${SITE[@]}" STRUCTURE_SOURCE=recompute "$L" --dry-run 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "STRUCTURE_SOURCE=recompute; use bundle or compute" && ok "STRUCTURE_SOURCE outside {bundle, compute}: refused" || bad "bogus source: rc=$rc"
    rm -rf "${C:?}/results" "${C:?}/logs"
else
    echo "  (real R with data.table, or real .rds files in the stub bundle, not available: CP-07 checks skipped)"
fi

section "Run record: the adapter's counts and a stratum skipped below MIN_STRATUM_N"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"
RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; T="${RD%/}/trace.tsv"
row="$(awk -F'\t' 'NR > 1 && $1 == "gwas" {print $15, $16, $17, $18, $23; exit}' "$T")"
[[ "$row" == "120 900 950 2 ok" ]] && ok "gwas rows: n_null 120, n_tested 900, n_pass_mac 950, n_failed 2, task_status ok (from run_counts.tsv)" || bad "counts row: '$row'"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 FAKE_ADAPTER_STATUS=skipped_below_min_stratum_n FAKE_N_NULL=31 "$L" 2>&1)"
RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"
grep -q '| gwas | 22 | 22 | 0 | 0 | 22 |' "${RD%/}/summary.md" && ok "summary.md: 22 gwas tasks exit 0, all 22 skipped below MIN_STRATUM_N" || bad "summary: $(grep '| gwas' "${RD%/}/summary.md")"
grep -q 'Stratum EUR: skipped on every chromosome (below MIN_STRATUM_N); not pooled' "${C}"/logs/combine_os_*.out && ok "combine says the stratum was skipped below MIN_STRATUM_N and is not pooled" || bad "combine message: $(cat "${C}"/logs/combine_os_*.out)"

section "CP-11: qc_assert / qc_gate, sample accounting at every join, gates between steps"
QG="${C}/bin/qc_gate.sh"; QD="${W}/qc_unit"; rm -rf "${QD:?}"; mkdir -p "${QD}/assertions.d"
out="$("$QG" --require pcair_pc_merge --dir "$QD" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "missing assertion pcair_pc_merge" && ok "gate: no pcair_pc_merge row -> non-zero, 'missing assertion'" || bad "missing: rc=$rc $out"
printf 'pcair_pc_merge\tPASS\t8\tevery row has PCs\n' > "${QD}/assertions.d/a.tsv"
out="$("$QG" --require pcair_pc_merge --dir "$QD" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ok "gate: the row says PASS -> exit 0" || bad "pass: rc=$rc $out"
printf 'pcair_pc_merge\tFAIL\t8\t2 of 8 rows have no PCs\n' > "${QD}/assertions.d/b.tsv"
out="$("$QG" --require pcair_pc_merge --dir "$QD" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "assertion pcair_pc_merge failed: 2 of 8 rows have no PCs" && ok "gate: a FAIL row -> non-zero, naming the id and the reason" || bad "fail: rc=$rc $out"
out="$(QC_GATE_OVERRIDE=other,pcair_pc_merge "$QG" --require pcair_pc_merge --dir "$QD" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "overridden: pcair_pc_merge" && grep -q $'^pcair_pc_merge\tOVERRIDE\tNA\tQC_GATE_OVERRIDE by ' "${QD}"/assertions.d/*.override.*.tsv \
    && ok "QC_GATE_OVERRIDE=<id> proceeds and records an OVERRIDE row" || bad "override: rc=$rc $out"
out="$("$QG" --dir "$QD" 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "--require is empty" && ok "a gate that requires nothing is refused (no skip-all)" || bad "empty require: rc=$rc"
"$QG" --collect --dir "$QD" >/dev/null && [[ "$(head -1 "${QD}/qc_assertions.tsv")" == $'id\tverdict\tn\tmessage' && "$(wc -l < "${QD}/qc_assertions.tsv")" -eq 4 ]] \
    && [[ "$(head -1 "${QD}/sample_accounting.tsv")" == $'step\tstratum\ttrait\tchromosome\tn_in\tn_out\tn_removed\treason' ]] \
    && ok "--collect: qc_assertions.tsv (id verdict n message) and sample_accounting.tsv headers and rows" || bad "collect: $(cat "${QD}/qc_assertions.tsv")"
# Every id the adapter files is on the combine gate's list, and the other way round
filed="$(grep -o 'qc_assert("adapter_[a-z_]*"' "${C}/bin/tractor_genesis_adapter.R" | sed 's/qc_assert("//; s/"//' | sort -u | paste -sd, -)"
req="$(bash -c "source '${C}/bin/slurm_utils.sh'; echo \"\${QC_REQUIRE_GWAS}\"" | tr ',' '\n' | sort -u | paste -sd, -)"
[[ -n "$filed" && "$filed" == "$req" ]] && ok "the adapter files exactly the ids the combine gate requires ($req)" || bad "adapter ids '$filed' vs gate '$req'"
grep -q 'stop("sample ", off_grm\[1\], " missing from GRM "' "${C}/bin/tractor_genesis_adapter.R" \
    && ! grep -q 'Warning: Kinship matrix missing' "${C}/bin/tractor_genesis_adapter.R" && ok "adapter: a joined sample missing from the GRM is a FAIL and a stop, not a warning" || bad "adapter GRM stop"
! grep -q 'all.x = TRUE' "${C}/bin/genesis_pcair_pcrelate.R" && grep -q 'merge_pcs_checked(ph, pcs' "${C}/bin/genesis_pcair_pcrelate.R" \
    && ok "comparator: the all.x merge with a stdout-only count is gone; merge_pcs_checked files pcair_pc_merge" || bad "comparator merge"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("data.table", quietly = TRUE))' >/dev/null 2>&1; then
    rm -rf "${QD:?}"
    out="$(GWAS_QC_DIR="$QD" "${REAL_RSCRIPT}" -e '
        suppressPackageStartupMessages(library(data.table)); source(commandArgs(TRUE)[1])
        ph  <- data.table(FID = c("A","B","C"), IID = c("A","B","C"), sample_id = c("A","B","C"), os_time = 1:3)
        pcs <- data.table(sample_id = c("A","B","D"), PC1 = c(.1,.2,.3), PC2 = c(.4,.5,.6))
        m <- merge_pcs_checked(ph, pcs, stratum = "EUR", what = "toy")
        cat("COLS", names(m), "\n")' "${C}/bin/qc_assert.R" 2>&1)"
    "$QG" --collect --dir "$QD" >/dev/null
    has "$out" "COLS FID IID sample_id os_time PC1 PC2" && grep -q $'^pcair_pc_merge\tFAIL\t3\ttoy (EUR): 1 of 3 rows have no PCs (not in the genotype set?), e.g. C$' "${QD}/qc_assertions.tsv" \
        && grep -q $'^pc_merge\tEUR\tNA\tNA\t3\t2\t1\t' "${QD}/sample_accounting.tsv" \
        && ok "merge_pcs_checked: a phenotype row without PCs is a FAIL naming it, with a pc_merge accounting row 3 -> 2" || bad "merge_pcs_checked: $out $(cat "${QD}"/*.tsv)"
    # The toy PLINK set the cluster checks use: a valid SNP-major .bed, T_DUP equal to T001
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_plink.R" "${W}/toy" 10 40 duplicate >/dev/null 2>&1
    out="$("${REAL_RSCRIPT}" -e '
        f <- commandArgs(TRUE)[1]; n <- 11; m <- 40; nb <- ceiling(n / 4)
        b <- as.integer(readBin(paste0(f, ".bed"), "raw", 1e5)); stopifnot(identical(b[1:3], c(108L, 27L, 1L))); b <- b[-(1:3)]
        g <- function(s) { x <- b[(s - 1) * nb + 1:nb]; c(2, NA, 1, 0)[unlist(lapply(x, function(y) (y %/% 4^(0:3)) %% 4))[1:n] + 1] }
        G <- sapply(1:m, g); ph <- read.delim(paste0(f, ".phenotypes.tsv"))
        cat(length(b) == m * nb, !anyNA(G), identical(G[1, ], G[11, ]), nrow(ph), "\n")' "${W}/toy" 2>&1)"
    [[ "$out" == "TRUE TRUE TRUE 14 " ]] && [[ "$(wc -l < "${W}/toy.bim")" -eq 40 && "$(tail -1 "${W}/toy.fam" | cut -d' ' -f2)" == T_DUP ]] \
        && ok "tests/toy/make_toy_plink.R: a valid SNP-major .bed, T_DUP copies T001, 3 phenotype rows not genotyped" || bad "toy plink: $out"
    # End to end through the fake Slurm: step 0 (real ingest) files pcair_pc_merge, the GWAS tasks
    # pass their gate, the stub adapter files its six ids, combine passes its gate
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"
    RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
    ex="$(awk -F'\t' 'NR > 1 {print $1, $14}' "${RD}/trace.tsv" | sort | uniq -c | tr -s ' ' | paste -sd'|' -)"
    [[ "$ex" == " 1 combine 0| 22 gwas 0| 1 pcair 0| 1 unrelated_set 0" ]] && grep -q "QC GATE: passed (pcair_pc_merge,duplicates_removed,unrelated_set)" "${C}"/logs/gwas_os_EUR_*_1.out \
        && grep -q "QC GATE: passed (adapter_stratum_check,adapter_sample_join,adapter_grm_cover,adapter_model_n,adapter_null_converged,adapter_hapcount_sum,adapter_relatedness,adapter_study_term)" "${C}"/logs/combine_os_*.out \
        && ok "launch: survival GWAS tasks gate on pcair_pc_merge, duplicates_removed and unrelated_set, combine on the adapter's seven ids; all pass" || bad "e2e gates: $ex"
    QA="${RD}/qc/qc_assertions.tsv"; SA="${RD}/qc/sample_accounting.tsv"
    [[ "$(awk -F'\t' '$1 == "pcair_pc_merge" && $2 == "PASS"' "$QA" | wc -l)" -eq 5 ]] && grep -q $'^structure_ingest\tPASS\t8\t' "$QA" && grep -q $'^duplicates_removed\tPASS\t0\t' "$QA" \
        && ok "run record qc/qc_assertions.tsv: pcair_pc_merge PASS for cohort + 4 strata, duplicates_removed and structure_ingest PASS" || bad "assertions: $(cut -f1,2 "$QA" | sort | uniq -c)"
    grep -q $'^phenotype_to_fam\tcohort\tNA\tNA\t8\t8\t0\t' "$SA" && grep -q $'^stratum\tEUR\tNA\tNA\t8\t3\t5\t' "$SA" && grep -q $'^pc_merge\tEUR\tNA\tNA\t3\t3\t0\t' "$SA" \
        && ok "qc/sample_accounting.tsv: phenotype -> .fam 8 -> 8, EUR stratum 8 -> 3, PC merge 3 -> 3" || bad "accounting: $(cat "$SA")"
    grep -q '^## QC assertions' "${RD}/summary.md" && grep -q '| pcair_pc_merge | 5 | 5 | 0 | 0 | 0 |' "${RD}/summary.md" \
        && ok "summary.md: a QC assertions table" || bad "summary qc: $(sed -n '/## QC/,$p' "${RD}/summary.md")"
    cp "${C}/results/pcair/qc_assertions.tsv" "${W}/struct_qc.keep"
    # An adapter join that fails stops combine; QC_GATE_OVERRIDE=<id> lets it through, recorded
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results/run_record" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 FAKE_ADAPTER_QC_FAIL=adapter_grm_cover "$L" 2>&1)"
    RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
    [[ "$(awk -F'\t' 'NR > 1 && $1 == "combine" {print $14}' "${RD}/trace.tsv")" == 3 ]] && grep -q "QC GATE: assertion adapter_grm_cover failed: stub adapter" "${C}"/logs/combine_os_*.out \
        && grep -q -- '- FAIL adapter_grm_cover: stub adapter' "${RD}/summary.md" \
        && ok "a FAIL from the adapter: combine stops (exit 3) naming the id; summary.md lists it" || bad "combine gate: $(tail -3 "${C}"/logs/combine_os_*.out)"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results/run_record" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 FAKE_ADAPTER_QC_FAIL=adapter_grm_cover QC_GATE_OVERRIDE=adapter_grm_cover "$L" 2>&1)"
    RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
    [[ "$(awk -F'\t' 'NR > 1 && $1 == "combine" {print $14}' "${RD}/trace.tsv")" == 0 ]] && grep -q $'^adapter_grm_cover\tOVERRIDE\t' "${RD}/qc/qc_assertions.tsv" \
        && grep -q $'^QC_GATE_OVERRIDE\tadapter_grm_cover\tenvironment$' "${RD}/params.tsv" \
        && ok "QC_GATE_OVERRIDE=adapter_grm_cover: combine runs; OVERRIDE row in qc_assertions.tsv, the switch in params.tsv" || bad "override e2e"
    # SKIP_PCAIR=true: the reused structure's verdicts are carried in, marked; without them the GWAS gate stops
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results/run_record" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 SKIP_PCAIR=true "$L" 2>&1)"
    RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
    grep -q $'^pcair_pc_merge\tPASS\t.*\[carried from .*results/pcair/qc_assertions.tsv, SKIP_PCAIR=true\]$' "${RD}/qc/qc_assertions.tsv" \
        && [[ "$(awk -F'\t' 'NR > 1 && $1 == "gwas" && $14 == 0' "${RD}/trace.tsv" | wc -l)" -eq 22 ]] \
        && ok "SKIP_PCAIR=true: the structure verdicts are carried into the run, marked as carried; GWAS runs" || bad "carry: $(head -3 "${RD}/qc/qc_assertions.tsv")"
    rm -f "${C}/results/pcair/qc_assertions.tsv"; rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results/run_record" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 SKIP_PCAIR=true "$L" 2>&1)"
    RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
    has "$out" "qc_assertions.tsv not found; the GWAS jobs' QC gate will stop on a missing pcair_pc_merge" \
        && [[ "$(awk -F'\t' 'NR > 1 && $1 == "gwas" && $14 == 3' "${RD}/trace.tsv" | wc -l)" -eq 22 ]] \
        && grep -q "QC GATE: missing assertion pcair_pc_merge" "${C}"/logs/gwas_os_EUR_*_1.err \
        && ok "SKIP_PCAIR=true with no verdicts to carry: warned at launch; every GWAS task stops at its gate (exit 3)" || bad "no carry: $(awk -F'\t' 'NR > 1 {print $1, $14}' "${RD}/trace.tsv" | sort | uniq -c)"
    cp "${W}/struct_qc.keep" "${C}/results/pcair/qc_assertions.tsv"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
else
    echo "  (real R with data.table not available: CP-11 R-side checks skipped)"
fi
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1)"
has "$out" "[DRY-RUN] QC gate: bin/qc_gate.sh --require pcair_pc_merge" && ok "DRY_RUN=1 GWAS task shows its gate" || bad "dry gate: $out"

section "CP-08: covariates exist and are numeric; the list used is written above every results table"
A="${C}/bin/tractor_genesis_adapter.R"
l_chk="$(grep -n 'check_covariates(pheno, covariates_requested' "$A" | cut -d: -f1)"; l_rd="$(grep -n 'tractor_read_full(tractor_files' "$A" | head -1 | cut -d: -f1)"
l_fit="$(grep -n 'ff <- fit_recorded(fitNullModel(' "$A" | cut -d: -f1)"; l_cox="$(grep -n 'ff <- fit_recorded(coxph(' "$A" | cut -d: -f1)"   # the fits, warnings kept (30 Nov 2026)
[[ -n "$l_chk" && "$l_chk" -lt "$l_rd" && "$l_chk" -lt "$l_fit" && "$l_chk" -lt "$l_cox" ]] && grep -q 'if (length(covariates) > 0) check_covariates(pheno, covariates, opt\$phenotype)' "$A" \
    && ok "adapter: covariates checked right after the phenotype is read, before Tractor files or any fit (again with global-ancestry columns)" || bad "adapter check order: $l_chk $l_rd $l_fit $l_cox"
[[ "$(grep -c 'fwrite_sumstats(' "$A")" -eq 6 && "$(grep -c '^[^#]*[^_]fwrite(' "$A")" -eq 0 ]] && ok "adapter: all six results tables written through fwrite_sumstats (## covariates=)" || bad "adapter writers: $(grep -n 'fwrite' "$A")"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    out="$("${REAL_RSCRIPT}" -e '
        suppressPackageStartupMessages(library(data.table)); source(file.path(commandArgs(TRUE)[1], "qc_assert.R"))
        ph <- data.table(sample_id = c("A","B"), age = c(5, 6), sex = c(1L, 2L), PC1 = c(.1, .2), sexc = c("M","F"))
        r <- function(e) tryCatch({ eval(e); "passed" }, error = function(err) conditionMessage(err))
        cat(r(quote(check_covariates(ph, c("age","sex","PC1","PCX"), "pheno.tsv"))), "\n")
        setnames(ph, c("sex", "sexc"), c("sexn", "sex"))
        cat(r(quote(check_covariates(ph, c("age","sex"), "pheno.tsv"))), "\n")
        cat(r(quote(check_covariates(ph, c("age","sexn","PC1"), "pheno.tsv"))), "\n")' "${C}/bin" 2>&1)"
    has "$out" "covariate PCX not found in pheno.tsv" && has "$out" "covariate sex is not numeric (character in pheno.tsv, e.g. 'M')" && has "$out" "passed" \
        && ok "check_covariates: 'covariate PCX not found', 'sex is not numeric', numeric columns pass" || bad "check_covariates: $out"
    TD="${W}/cp08"; rm -rf "${TD:?}"; mkdir -p "$TD"
    out="$("${REAL_RSCRIPT}" -e '
        suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE); source(file.path(a[1], "sumstats_io.R"))
        x <- data.table(CHR = c(1L, 1L), POS = c(100L, 200L), ID = c("1:100", "1:200"), REF = "A", ALT = "G", N = 10L, P_JOINT = c(.5, .01), BETA_EUR = c(.1, -.2), SE_EUR = c(.05, .05))
        for (f in file.path(a[2], c("t.tsv.gz", "t.tsv"))) {
            fwrite_sumstats(x, f, c(covariates = "sex,age_at_diagnosis,PC1"))
            m <- sumstats_meta(f); y <- fread(f)
            cat(basename(f), m, "|", sumstats_meta_value(m, "covariates"), "|", identical(names(y), names(x)), nrow(y), "\n") }' "${C}/bin" "$TD" 2>&1)"
    has "$out" "t.tsv.gz ## covariates=sex,age_at_diagnosis,PC1 | sex,age_at_diagnosis,PC1 | TRUE 2" && has "$out" "t.tsv ## covariates=sex,age_at_diagnosis,PC1 | sex,age_at_diagnosis,PC1 | TRUE 2" \
        && ok "fwrite_sumstats: '## covariates=' line, then the table (gz and plain); fread reads past it" || bad "fwrite_sumstats: $out"
    # meta_analyze_strata.R carries the strata's covariates line: once when they agree, per stratum otherwise
    cp "${TD}/t.tsv.gz" "${TD}/EUR.sumstats.gz"; cp "${TD}/t.tsv.gz" "${TD}/AFR.sumstats.gz"
    "${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir "$TD" --strata EUR,AFR --output "${TD}/P1.gz" --threads 1 >/dev/null 2>&1
    m1="$(zcat "${TD}/P1.gz" 2>/dev/null | grep '^## covariates')"
    (cd "$TD" && zcat t.tsv.gz | sed 's/^## covariates=.*/## covariates=sex,PC1/' | gzip > AFR.sumstats.gz)
    "${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir "$TD" --strata EUR,AFR --output "${TD}/P2.gz" --threads 1 >/dev/null 2>&1
    m2="$(zcat "${TD}/P2.gz" 2>/dev/null | grep '^## covariates' | paste -sd'|' -)"
    [[ "$m1" == "## covariates=sex,age_at_diagnosis,PC1" && "$m2" == "## covariates_EUR=sex,age_at_diagnosis,PC1|## covariates_AFR=sex,PC1" ]] \
        && ok "meta_analyze_strata.R: POOLED carries '## covariates=' (one line if the strata agree, one per stratum if not)" || bad "meta header: '$m1' / '$m2'"
else
    echo "  (real R with data.table and optparse not available: CP-08 R-side checks skipped)"
fi
if python3 -c 'import pandas' >/dev/null 2>&1; then
    TD="${W}/cp08py"; rm -rf "${TD:?}"; mkdir -p "$TD"
    printf '## covariates=sex,PC1\nCHR\tPOS\tID\tP\tBETA\n1\t100\t1:100\t1e-9\t0.1\n1\t200\t1:200\t0.5\t0.2\n' | gzip > "${TD}/in.tsv.gz"
    python3 -I "${C}/bin/filter_gwas_results.py" --input "${TD}/in.tsv.gz" --output "${TD}/out.tsv" --significant "${TD}/sig.tsv" >/dev/null 2>&1
    [[ "$(head -1 "${TD}/sig.tsv" 2>/dev/null)" == $'CHR\tPOS\tID\tP\tBETA' && "$(wc -l < "${TD}/sig.tsv")" -eq 2 ]] \
        && ok "filter_gwas_results.py reads past the '## covariates=' line" || bad "python reader: $(cat "${TD}/sig.tsv" 2>&1)"
fi
grep -q "run_table_annovar.sh" "${C}/modules/local/enhanced_annotation/main.nf" && grep -q "/^##/ && !h { next }" "${C}/bin/sumstats_to_avinput.sh" \
    && ok "ANNOVAR input (Nextflow, bin/sumstats_to_avinput.sh) skips '##' lines and finds the columns in the header (tests/test_followup_annot_ldsc_plots.sh)" || bad "annovar avinput"
# The launch: covariates from the bundle unless set; every name checked before queuing
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"
RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
COVS="sex,age_at_diagnosis,wbc_dx_log10,cyto_risk,PC1,PC2,PC3,PC4,PC5"
grep -q $'^COVARIATES\t'"${COVS}"$'\tbundle$' "${RD}/params.tsv" && grep -q -- "--covariates ${COVS},mrd_level " "${C}"/logs/gwas_os_EUR_*_1.out \
    && ok "COVARIATES unset: the bundle's covariates.txt + PC1..PC<N_PCS_MODEL=5>, recorded in params.tsv (set_by bundle) and passed to the adapter (os: + mrd_level, the trend term)" || bad "default covariates: $(grep COVARIATES "${RD}/params.tsv")"
S="${C}/results/gwas/os/EUR.sumstats.gz"
[[ "$(zcat "$S" | head -1)" == "## covariates=${COVS},mrd_level" && "$(zcat "$S" | grep -c '^## ')" -eq 1 && "$(zcat "$S" | grep -c '^CHR')" -eq 1 && "$(zcat "$S" | wc -l)" -eq 24 ]] \
    && ok "combine: '## covariates=' kept once, then one header and the 22 chromosomes' rows" || bad "combined: $(zcat "$S" 2>&1 | head -4)"
[[ "$(zcat "$S" | awk -F'\t' '!/^##/ && NR > 2 {print $1}' | paste -sd, -)" == "$(seq 1 22 | paste -sd, -)" ]] \
    && ok "combine: chromosomes in genomic order 1..22, not text order (1, 10, 11, ..., 2)" || bad "chromosome order: $(zcat "$S" | awk -F'\t' '!/^##/ && NR > 2 {print $1}' | paste -sd, -)"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 'FAKE_META_CHR7=## covariates=sex' "$L" 2>&1)"
RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
[[ "$(awk -F'\t' 'NR > 1 && $1 == "combine" {print $14}' "${RD}/trace.tsv")" == 1 ]] && grep -q "chr7.tractor_genesis.genomic_order.tsv.gz has other '##' lines than" "${C}"/logs/combine_os_*.out \
    && ok "combine: a chromosome with another covariate list stops the job, naming the file" || bad "meta mismatch: $(tail -3 "${C}"/logs/combine_os_*.out)"
out="$(cd /tmp && env "${SITE[@]}" COVARIATES=age,sex,PC1,PCX "$L" --dry-run 2>&1)"
has "$out" "WARNING: covariate age is not a column of ${C}/data/handoff/phenotypes/phenotypes.tsv" && has "$out" "WARNING: covariate PCX is not a column of ${C}/data/handoff/phenotypes/phenotypes.tsv" \
    && ok "COVARIATES=age,sex,PC1,PCX --dry-run: names age and PCX (not in the phenotype / PC files)" || bad "dry covariates: $(grep -i covariate <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" COVARIATES=age,sex,PC1,PCX "$L" 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: covariate PCX is not a column of" && ok "... and a launch refuses before queuing (exit 2)" || bad "launch covariates: rc=$rc"
out="$(cd /tmp && env "${SITE[@]}" COVARIATES=sex,PC6 "$L" --dry-run 2>&1)"
has "$out" "covariate PC6 is not a column of ${C}/data/handoff/structure/strata/EUR.pcair.pcs.tsv" && ! has "$out" "PC6 is not a column of ${C}/data/handoff/structure/cohort.pcair.pcs.tsv" \
    && ok "a PC the stratum files lack is named per file (the cohort file has PC6)" || bad "PC6: $(grep PC6 <<< "$out")"
mv "${C}/data/handoff/phenotypes/covariates.txt" "${W}/cov.away"
out="$(cd /tmp && env "${SITE[@]}" "$L" 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: no covariates: COVARIATES is not set and ${C}/data/handoff/phenotypes/covariates.txt is missing" \
    && ok "no COVARIATES and no covariates.txt: refused" || bad "no covariates.txt: rc=$rc $(grep -i covariat <<< "$out")"
mv "${W}/cov.away" "${C}/data/handoff/phenotypes/covariates.txt"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"

section "CP-13: one of each duplicate / MZ pair (kinship > 0.3536) leaves the GWAS phenotype"
check "comparator: duplicates selected from the PC-Relate kinship, call rate from the pruned SNPs, removed before the PC merge" \
    grep -q 'dups <- select_duplicates(kin_mat, call_rate)' "${C}/bin/genesis_pcair_pcrelate.R"
check "comparator: writes <prefix>.removed_duplicates.tsv and files duplicates_removed" \
    grep -q 'qc_assert("duplicates_removed", TRUE' "${C}/bin/genesis_pcair_pcrelate.R"
check "the GWAS gate requires duplicates_removed" grep -q '^QC_REQUIRE_STRUCTURE="pcair_pc_merge,duplicates_removed"$' "${C}/bin/slurm_utils.sh"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("data.table", quietly = TRUE))' >/dev/null 2>&1 \
   && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"; then
    out="$("${REAL_RSCRIPT}" -e '
        source(file.path(commandArgs(TRUE)[1], "duplicates.R")); f <- file.path(commandArgs(TRUE)[2], "cr")
        n <- 6; m <- 8; G <- matrix(0L, m, n); G[1:2, 2] <- 1L; G[1:4, 5] <- 1L; pad <- cbind(G, matrix(0L, m, 2))   # 01 = missing
        bytes <- as.vector(sapply(1:m, function(i) c(sum(pad[i, 1:4] * 4^(0:3)), sum(pad[i, 5:8] * 4^(0:3)))))
        con <- file(paste0(f, ".bed"), "wb"); writeBin(as.raw(c(0x6c, 0x1b, 0x01, bytes)), con); close(con)
        ids <- paste0("S", 1:6); write.table(data.frame(ids, ids, 0, 0, 0, -9), paste0(f, ".fam"), quote = FALSE, row.names = FALSE, col.names = FALSE)
        cr <- bed_call_rate(f, ids); cat("CR", cr, "\n")
        k <- diag(0.5, 6); dimnames(k) <- list(ids, ids); cat("CLEAN", nrow(select_duplicates(k)), "\n")
        k["S1", "S2"] <- k["S2", "S1"] <- 0.49; k["S2", "S3"] <- k["S3", "S2"] <- 0.48; k["S5", "S6"] <- k["S6", "S5"] <- 0.5; k["S4", "S6"] <- k["S6", "S4"] <- 0.3
        d <- select_duplicates(k, cr); cat("DUP", paste(d$kept_iid, d$removed_iid, sep = ">"), "\n"); cat("WHY", d$reason[d$removed_iid == "S3"], "\n")' \
        "${C}/bin" "$W" 2>&1)"
    has "$out" "CR 1 0.75 1 1 0.5 1" && has "$out" "CLEAN 0" && has "$out" "DUP S1>S3 S1>S2 S6>S5" && has "$out" "grouped with S1 through S2" \
        && ok "select_duplicates / bed_call_rate: groups joined by pairs > 0.3536 keep the highest call rate (ties: first ID); 0.3 is not a duplicate" || bad "duplicates unit: $out"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"; mkdir -p "${C}/logs"
    jid="$(pcair)"
    D="${C}/results/pcair/cohort.removed_duplicates.tsv"
    [[ "$(cat "$D")" == $'kept_iid\tremoved_iid\tkinship\treason' ]] && grep -q $'^duplicates_removed\tPASS\t0\tshipped kinship checked for pairs > 0.3536: 0 sample(s) removed .*upstream: duplicates_removed=no, 0 listed' "${C}/results/pcair/qc_assertions.tsv" \
        && ok "clean bundle: header-only cohort.removed_duplicates.tsv, duplicates_removed PASS naming the upstream record" || bad "clean: $(cat "$D" "${C}/results/pcair/qc_assertions.tsv" 2>&1)"
    KIN="${C}/data/handoff/structure/cohort.pcrelate.kinship.rds"; cp "$KIN" "${W}/kin.keep"
    "${REAL_RSCRIPT}" -e 'f <- commandArgs(TRUE)[1]; m <- readRDS(f); m["S001", "S002"] <- m["S002", "S001"] <- 0.49; saveRDS(m, f)' "$KIN"
    jid="$(pcair)"
    [[ "$(tail -n +2 "$D" | cut -f1,2)" == $'S001\tS002' ]] && ! grep -q '^S002\b' <(cut -f3 "${C}/results/pcair/EUR.phenotypes.with_pcs.tsv") \
        && ! cut -f3 "${C}/results/pcair/cohort.phenotypes.with_pcs.tsv" | grep -qx S002 && cut -f3 "${C}/results/pcair/EUR.phenotypes.with_pcs.tsv" | grep -qx S001 \
        && grep -q $'^duplicates_removed\tPASS\t1\t' "${C}/results/pcair/qc_assertions.tsv" && grep -q $'^duplicates\tcohort\tNA\tNA\t8\t7\t1\t' "${C}"/results/qc/accounting.d/duplicates.*.tsv \
        && ok "S001-S002 at 0.49: S002 removed (equal call rate, first ID kept), absent from every with_pcs phenotype; PASS; accounting 8 -> 7" || bad "dup: $(cat "$D"; cut -f3 "${C}/results/pcair/EUR.phenotypes.with_pcs.tsv" | paste -sd' ')"
    # call rate decides: S001 missing every call in the stub .bed -> S002 stays
    BED="${C}/data/handoff/genotypes/cohort.hardcall.maf01.bed"; cp "$BED" "${W}/bed.keep"
    { printf '\x6c\x1b\x01'; for v in 1 2 3 4; do printf '\x01\x00'; done; } > "$BED"     # S001 = code 01 (missing) at all 4 sites
    jid="$(pcair)"
    [[ "$(tail -n +2 "$D" | cut -f1,2)" == $'S002\tS001' ]] && grep -q "kept the higher call rate (1.0000 vs 0.0000)" "$D" \
        && ok "the higher call rate stays (S001 has no calls in the .bed: S002 kept)" || bad "call rate tiebreak: $(cat "$D")"
    cp "${W}/bed.keep" "$BED"
    # the bundle's own record contradicted: FAIL (the GWAS gate then stops)
    MAN="${C}/data/handoff/manifest.tsv"; cp "$MAN" "${W}/man.keep"; sed -i 's/^# duplicates_removed\tno$/# duplicates_removed\tyes/' "$MAN"
    jid="$(pcair)"
    grep -q $'^duplicates_removed\tFAIL\t1\t.*the manifest says duplicates_removed=yes, yet 1 pair(s) > 0.3536 remain in the shipped kinship' "${C}/results/pcair/qc_assertions.tsv" \
        && ok "manifest says duplicates_removed=yes but a pair remains: duplicates_removed FAIL" || bad "manifest yes: $(grep duplicates_removed "${C}/results/pcair/qc_assertions.tsv")"
    cp "${W}/man.keep" "$MAN"; cp "${W}/kin.keep" "$KIN"
    UP="${C}/data/handoff/qc/removed_duplicates.tsv"; cp "$UP" "${W}/up.keep"; printf 'S004\tS003\t0.5\tduplicate\n' >> "$UP"
    jid="$(pcair)"
    grep -q $'^duplicates_removed\tFAIL\t0\t.*qc/removed_duplicates.tsv lists 1 removed sample(s) still in the .fam (e.g. S003)' "${C}/results/pcair/qc_assertions.tsv" \
        && ok "upstream lists a removed sample that is still in the .fam: FAIL" || bad "upstream list: $(grep duplicates_removed "${C}/results/pcair/qc_assertions.tsv")"
    cp "${W}/up.keep" "$UP"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
else
    echo "  (real R with data.table, or real .rds files in the stub bundle, not available: CP-13 R-side checks skipped)"
fi

section "CP-14: --p-col with P_JOINT first in the plot and filter scripts; the QQ lambda is the plotted column's"
QQ="${C}/bin/create_qq_plot.R"; MH="${C}/bin/create_manhattan_plot.R"; SU="${C}/bin/sumstats_utils.R"
! grep -q 'lambda_gc <- as.numeric(readLines(args$lambda_gc)' "$QQ" "$MH" && grep -q 'writeLines(format(lambda_gc, digits = 6), paste0(args$output_prefix, ".lambda.txt"))' "$QQ" \
    && ok "QQ: the computed lambda is never overwritten by --lambda-gc; it is written to <prefix>.lambda.txt (Manhattan: same lambda in the title)" || bad "lambda overwrite still there"
grep -q 'fread(cmd = paste("zcat", shQuote(path)), skip = skip)' "$SU" \
    && [[ "$(grep -c 'read_sumstats_std(args$sumstats, p_col = args$p_col)' "$QQ" "$MH" "${C}/bin/create_regional_plots.R" | awk -F: '{s += $2} END {print s}')" -eq 3 ]] \
    && ok "plot scripts read through bin/sumstats_utils.R (read_sumstats_std with --p-col), which reads .gz through zcat (path quoted)" || bad "zcat / shared reader"
if [[ -n "${REAL_RSCRIPT}" ]]; then
    out="$("${REAL_RSCRIPT}" -e '
        for (f in commandArgs(TRUE)) {
            suppressPackageStartupMessages(source(f))
            nm <- c("CHROM", "POS", "ID", "P_EUR", "P_JOINT")
            r <- function(...) tryCatch(resolve_p_col(...), error = function(e) paste("ERR", conditionMessage(e)))
            cat(basename(f), r(nm), r(nm, "P_EUR"), r(nm, "p_eur"), r(c("CHR", "P"), NULL), "|", r(nm, "P_AFR"), "|", r(c("CHR", "BETA")), "\n") }' "$SU" 2>&1)"
    want=" P_JOINT P_EUR P_EUR P | ERR --p-col P_AFR is not a column (P columns: P_EUR, P_JOINT) | ERR Could not detect the P-value column"
    has "$out" "sumstats_utils.R${want}" \
        && ok "resolve_p_col (bin/sumstats_utils.R, every plot and LAMBDA_GC): P_JOINT by default, --p-col P_EUR, unknown --p-col named with the P columns there are" || bad "resolver: $out"
fi
if python3 -c 'import pandas' >/dev/null 2>&1 && [[ -n "${REAL_RSCRIPT}" ]]; then
    TD="${W}/cp14"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" -e 'set.seed(1); n <- 100; d <- data.frame(CHROM = rep(1:2, each = 50), POS = rep(100000L + 10000L * (0:49), 2), ID = paste0("v", 1:n), P_JOINT = runif(n), P_EUR = runif(n))
        d$P_JOINT[3] <- 1e-9; d$P_EUR[7] <- 2e-9; d$P_EUR[8] <- 3e-6
        con <- gzfile(commandArgs(TRUE)[1], "w"); writeLines("## covariates=sex,PC1", con); write.table(d, con, sep = "\t", quote = FALSE, row.names = FALSE); close(con)' "${TD}/s.tsv.gz"
    F="${C}/bin/filter_gwas_results.py"
    a="$(python3 -I "$F" --input "${TD}/s.tsv.gz" --output "${TD}/a.tsv.gz" --significant "${TD}/a.sig.tsv" 2>&1)"
    b="$(python3 -I "$F" --input "${TD}/s.tsv.gz" --output "${TD}/b.tsv.gz" --significant "${TD}/b.sig.tsv" --p-col P_EUR 2>&1)"
    c="$(python3 -I "$F" --input "${TD}/s.tsv.gz" --output "${TD}/c.tsv.gz" --significant "${TD}/c.sig.tsv" --p-col P_AFR 2>&1)"; rc=$?
    has "$a" "P column: P_JOINT" && [[ "$(cut -f3 "${TD}/a.sig.tsv" | paste -sd, -)" == "ID,v3" ]] \
        && has "$b" "P column: P_EUR" && [[ "$(cut -f3 "${TD}/b.sig.tsv" | paste -sd, -)" == "ID,v7" && "$(zcat "${TD}/b.tsv.gz" | grep -v "^##" | cut -f3 | paste -sd, -)" == "ID,v7,v8" ]] && zcat "${TD}/b.tsv.gz" | grep -qx "## covariates=sex,PC1" \
        && [[ $rc -ne 0 ]] && has "$c" "--p-col P_AFR is not a column (P columns: P_JOINT, P_EUR)" \
        && ok "filter_gwas_results.py on 100 rows (CHROM POS ID P_JOINT P_EUR): P_JOINT by default, --p-col P_EUR, an unknown --p-col refused" || bad "filter: $a / $b / $c"
fi

section "Fisher P_JOINT on the pooled file: readers that pick a P column take P_TOTAL there and refuse P_JOINT (30 Nov 2026)"
if python3 -c 'import pandas' >/dev/null 2>&1 && [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("data.table", quietly = TRUE))' >/dev/null 2>&1; then
    TD="${W}/fisher"; rm -rf "${TD:?}"; mkdir -p "$TD"
    # a toy pooled table: P_JOINT tiny where P_TOTAL is not, and the other way round; and the same rows as a stratum's table
    "${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); source(file.path(commandArgs(TRUE)[1], "sumstats_io.R")); n <- 30
        d <- data.table(STRATUM = "POOLED", CHR = 22L, POS = 100000L + 1000L * seq_len(n), ID = sprintf("22:%d:A:G", 100000L + 1000L * seq_len(n)), REF = "A", ALT = "G",
                        N = 100L, BETA_TOTAL = 0.1, SE_TOTAL = 0.05, P_TOTAL = c(rep(1e-9, 3), runif(n - 3, 0.1, 1)), P_JOINT = c(rep(0.5, 3), rep(1e-9, n - 3)),
                        BETA_AFR = 0.1, SE_AFR = 0.1, BETA_EUR = 0.2, SE_EUR = 0.1)
        fwrite_sumstats(d, file.path(commandArgs(TRUE)[2], "pooled.sumstats.gz"), c(strata = "A,B", P_JOINT = "Fisher'"'"'s combination of the strata'"'"'s P_JOINT (descriptive)"))
        fwrite_sumstats(d, file.path(commandArgs(TRUE)[2], "stratum.sumstats.gz"), c(stratum = "A"))' "${C}/bin" "$TD"
    F="${C}/bin/filter_gwas_results.py"
    a="$(python3 -I "$F" --input "${TD}/pooled.sumstats.gz" --output "${TD}/a.tsv.gz" --significant "${TD}/a.sig.tsv" 2>&1)"
    b="$(python3 -I "$F" --input "${TD}/pooled.sumstats.gz" --output "${TD}/b.tsv.gz" --significant "${TD}/b.sig.tsv" --p-col P_JOINT 2>&1)"; rcb=$?
    c="$(python3 -I "$F" --input "${TD}/stratum.sumstats.gz" --output "${TD}/c.tsv.gz" --significant "${TD}/c.sig.tsv" 2>&1)"
    has "$a" "P column: P_TOTAL (P_JOINT in this file is Fisher's combination, descriptive: not used)" && [[ "$(tail -n +2 "${TD}/a.sig.tsv" | wc -l)" -eq 3 ]] \
        && [[ $rcb -ne 0 ]] && has "$b" "--p-col P_JOINT: in this file P_JOINT is Fisher's combination of the strata's P_JOINT" && has "$c" "P column: P_JOINT" \
        && ok "filter_gwas_results.py: on the pooled file P_TOTAL (3 hits, not the 27 Fisher ones), --p-col P_JOINT refused; a stratum's file keeps P_JOINT" || bad "filter fisher: $a | $b | $c"
    if "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "argparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
        q1="$("${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats "${TD}/pooled.sumstats.gz" --output-prefix "${TD}/q1" 2>&1)"
        q2="$("${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats "${TD}/pooled.sumstats.gz" --p-col P_JOINT --output-prefix "${TD}/q2" 2>&1)"; rq=$?
        m1="$("${REAL_RSCRIPT}" "${C}/bin/create_manhattan_plot.R" --sumstats "${TD}/pooled.sumstats.gz" --p-col P_JOINT --output-prefix "${TD}/m1" 2>&1)"; rmh=$?
        has "$q1" "P column: P_TOTAL" && [[ "$(cut -f1 "${TD}/q1.lambda.tsv" | tail -1)" == P_TOTAL ]] && [[ $rq -ne 0 && $rmh -ne 0 ]] && has "$q2" "in this file P_JOINT is Fisher's combination" && has "$m1" "in this file P_JOINT is Fisher's combination" \
            && ok "QQ / Manhattan scripts: P_TOTAL by default on the pooled file (lambda.tsv says so), --p-col P_JOINT refused" || bad "plots fisher: $q1 | $q2 | $m1"
    else
        echo "  SKIP the QQ / Manhattan run on the pooled file: argparse not installed"
    fi
    out="$("${REAL_RSCRIPT}" -e 'for (f in commandArgs(TRUE)) { suppressPackageStartupMessages(source(f))
            r <- function(...) tryCatch(resolve_p_col(...), error = function(e) "ERR"); nm <- c("P_JOINT", "P_TOTAL", "P_EUR")
            cat(basename(f), r(nm, NULL, TRUE), r(nm, "P_JOINT", TRUE), r(nm, "P_EUR", TRUE), r(nm), r(c("P_JOINT", "X"), NULL, TRUE), "\n") }' "${C}/bin/sumstats_utils.R" 2>&1)"
    has "$out" "sumstats_utils.R P_TOTAL ERR P_EUR P_JOINT ERR" \
        && ok "resolve_p_col(fisher = TRUE): P_TOTAL by default, P_JOINT refused, another column allowed, no P_TOTAL refused; fisher = FALSE unchanged" || bad "resolver fisher: $out"
    if "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("optparse", "survival"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
        "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/all_chr" 60 30 AFR,EUR >/dev/null; mkdir -p "${TD}/prs"
        out="$(cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/calculate_prs_admixed.R" --method la_partial --weights pooled.sumstats.gz --tractor_prefix all_chr \
               --ancestries AFR,EUR --phenotype all_chr.phenotypes.tsv --trait os --output_prefix prs/os 2>&1)"; rc=$?
        [[ $rc -eq 0 ]] && has "$out" "variants selected on P_TOTAL" && has "$out" "kept 3 of 30 variants at P_TOTAL < 1e-05" \
            && ok "LA-PRS fallback on the pooled file: variants selected on P_TOTAL (3), not the Fisher P_JOINT (27)" || bad "la prs fisher: rc=$rc $(grep -i 'kept\|error' <<< "$out")"
    fi
    GX="${TD}/gxg"; mkdir -p "${GX}/out"
    if "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_plink.R" "${GX}/toy" 60 40 >/dev/null 2>&1 && cp "${GX}/toy.phenotypes.tsv" "${GX}/ph.tsv"; then
        { printf '## P_JOINT=Fisher'"'"'s combination of the strata'"'"'s P_JOINT (descriptive)\nCHR\tPOS\tID\tP_JOINT\tP_TOTAL\n'
          awk 'NR <= 6 {printf "%s\t%s\t%s\t%s\t%s\n", $1, $4, $2, (NR <= 2 ? "1e-6" : "0.5"), (NR <= 2 ? "0.5" : "1e-6")}' "${GX}/toy.bim"; } > "${GX}/ss_fisher.tsv"
        gx() { (cd "$GX" && GWAS_QC_DIR="${GX}/qc" "${REAL_RSCRIPT}" "${C}/bin/run_gxg_interaction.R" --sumstats ss_fisher.tsv --no_default_loci --geno toy --phenotype ph.tsv \
               --trait os --model survival --time_col os_time --event_col os_event --covariates sex,age_at_diagnosis --min_stratum_n 5 --output_prefix out/fisher --threads 1 "$@" 2>&1); }
        o1="$(gx)"; o2="$(gx --p_col P_JOINT)"; rc2=$?
        has "$o1" "ss_fisher.tsv : P_JOINT is Fisher's combination (descriptive): hits on P_TOTAL" && has "$o1" "ss_fisher.tsv : 4 hits at P <" \
            && [[ $rc2 -ne 0 ]] && has "$o2" "P_JOINT is Fisher's combination of the strata's P_JOINT (descriptive), not a test; use P_TOTAL" \
            && ok "GxG hit selection on the pooled file: P_TOTAL (4 hits, not the 2 Fisher ones); --p_col P_JOINT refused" || bad "gxg fisher: $(grep -i 'hits\|fisher\|error' <<< "$o1$o2" | head -5)"
    else
        bad "tests/toy/make_toy_plink.R failed: GxG Fisher check not run"
    fi
    n=0; for m in fine_mapping_utils gxg_interaction; do
        grep -q 'grepl("^## \*P_JOINT=Fisher"' "${C}/modules/local/${m}/main.nf" && grep -q 'if (fisher) "P_TOTAL" else "P_JOINT"' "${C}/modules/local/${m}/main.nf" && n=$((n + 1)); done
    # MAGMA_ANNOTATE reads through bin/magma_inputs.R, which uses read_sumstats_std (the Fisher rule above)
    grep -q 'magma_inputs.R' "${C}/modules/local/magma_annotate/main.nf" && grep -q 'read_sumstats_std(' "${C}/bin/magma_inputs.R" && n=$((n + 1))
    grep -q 'ss <- read_sumstats_std("${sumstats}")' "${C}/modules/local/lambda_gc/main.nf" && ! grep -q 'fread(' "${C}/modules/local/lambda_gc/main.nf" && n=$((n + 1))
    [[ $n -eq 4 ]] && ok "Nextflow EXTRACT_REGIONS, GXG: P_TOTAL when the input's '## P_JOINT=' line says Fisher; MAGMA_ANNOTATE (bin/magma_inputs.R) and LAMBDA_GC read through bin/sumstats_utils.R, whose rule is tested above" || bad "nextflow fisher: $n of 4"
else
    echo "  (pandas or real R with data.table not available: Fisher P_JOINT checks skipped)"
fi

section "Plots and LAMBDA_GC read every layout through bin/sumstats_utils.R; P column rule and lambda of the plotted column kept (merge of 4a01961)"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "argparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/plots"; rm -rf "${TD:?}"; mkdir -p "$TD"
    # a pooled table with the Fisher '## P_JOINT=' line, whose P_TOTAL, P_JOINT and P_<anc> differ in inflation; the same rows as
    # a stratum's table; and P_TOTAL as REGENIE (LOG10P), SAIGE (chr-prefixed CHR, p.value), GENESIS, PLINK2 and BOLT (.gz) tables
    "${REAL_RSCRIPT}" -e '
        suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE); source(file.path(a[1], "sumstats_io.R")); set.seed(5); n <- 600
        d <- data.table(STRATUM = "POOLED", CHR = rep(c(1L, 2L, 22L), each = n / 3), POS = rep(100000L + 1000L * seq_len(n / 3), 3), REF = "A", ALT = "G", N = 100L, N_STRATA = 2L,
                        BETA_TOTAL = 0.1, SE_TOTAL = 0.05, P_TOTAL = runif(n), P_JOINT = runif(n)^4, BETA_AFR = 0.1, SE_AFR = 0.1, P_AFR = runif(n), BETA_EUR = 0.2, SE_EUR = 0.1, P_EUR = runif(n)^2)
        d[, ID := sprintf("%d:%d:A:G", CHR, POS)]; d$P_TOTAL[5] <- 1e-10
        fwrite_sumstats(d, file.path(a[2], "pooled.sumstats.gz"), c(strata = "A,B", P_JOINT = "Fisher'"'"'s combination of the strata'"'"'s P_JOINT (descriptive)"))
        fwrite_sumstats(d[, !"N_STRATA"], file.path(a[2], "stratum.sumstats.gz"), c(stratum = "A", covariates = "sex,PC1"))
        p <- d$P_TOTAL
        fwrite(data.table(CHROM = d$CHR, GENPOS = d$POS, ID = d$ID, ALLELE0 = "A", ALLELE1 = "G", A1FREQ = 0.3, N = 100L, TEST = "ADD", BETA = 0.1, SE = 0.05, CHISQ = 1, LOG10P = -log10(p)), file.path(a[2], "s.regenie"), sep = " ")
        fwrite(data.table(CHR = paste0("chr", d$CHR), POS = d$POS, MarkerID = d$ID, Allele1 = "A", Allele2 = "G", BETA = 0.1, SE = 0.05, p.value = p), file.path(a[2], "s.saige.txt"), sep = "\t")
        fwrite(data.table(variant.id = seq_len(n), chr = d$CHR, pos = d$POS, n.obs = 100L, freq = 0.3, Score.pval = p, Est = 0.1, Est.SE = 0.05), file.path(a[2], "s.genesis.tsv"), sep = "\t")
        fwrite(data.table(`#CHROM` = d$CHR, POS = d$POS, ID = d$ID, REF = "A", ALT = "G", A1 = "G", OBS_CT = 100L, BETA = 0.1, SE = 0.05, P = p), file.path(a[2], "s.plink2.glm.linear"), sep = "\t")
        fwrite(data.table(SNP = d$ID, CHR = d$CHR, BP = d$POS, ALLELE1 = "G", ALLELE0 = "A", A1FREQ = 0.3, BETA = 0.1, SE = 0.05, P_BOLT_LMM = p), file.path(a[2], "s.bolt.stats.gz"), sep = "\t")
        lam <- function(x) median(qchisq(x, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
        for (cc in c("P_TOTAL", "P_JOINT", "P_EUR")) { x <- lam(d[[cc]])     # as the QQ lambda.tsv, the Manhattan log and LAMBDA_GC print it
            writeLines(c(format(x, digits = 6), as.character(round(x, 4)), as.character(signif(x, 4))), file.path(a[2], paste0("lambda.", cc))) }
        writeLines(c("lambda_gc\t9.99", "p_col\tP_JOINT"), file.path(a[2], "other.lambda.txt"))' "${C}/bin" "$TD"
    lam() { sed -n "${2}p" "${TD}/lambda.$1"; }   # lam <column> <1: format(digits = 6) | 2: round(4) | 3: signif(4)
    # the reader on seven layouts: format, the column P came from, rows kept, lambda, backgrounds (BETA_TOTAL is not one)
    out="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(source(file.path(commandArgs(TRUE)[1], "sumstats_utils.R"))); d <- commandArgs(TRUE)[2]
        for (f in c("pooled.sumstats.gz", "stratum.sumstats.gz", "s.regenie", "s.saige.txt", "s.genesis.tsv", "s.plink2.glm.linear", "s.bolt.stats.gz")) {
            x <- read_sumstats_std(file.path(d, f))
            cat(f, attr(x, "source_format"), attr(x, "p_col"), nrow(x), round(lambda_of(x$P), 4), paste0("[", paste(ancestries_in_sumstats(x), collapse = ","), "]"), "\n") }' "${C}/bin" "$TD" 2>&1)"
    T4="$(lam P_TOTAL 2)"; J4="$(lam P_JOINT 2)"
    has "$out" "pooled.sumstats.gz pooled_ivw P_TOTAL 600 ${T4} [AFR,EUR]" && has "$out" "stratum.sumstats.gz tractor_genesis P_JOINT 600 ${J4} [AFR,EUR]" \
        && has "$out" "s.regenie regenie LOG10P 600 ${T4} []" && has "$out" "s.saige.txt saige p.value 600 ${T4} []" && has "$out" "s.genesis.tsv genesis Score.pval 600 ${T4} []" \
        && has "$out" "s.plink2.glm.linear plink2 P 600 ${T4} []" && has "$out" "s.bolt.stats.gz bolt P_BOLT_LMM 600 ${T4} []" \
        && ok "read_sumstats_std: pooled (Fisher line: P_TOTAL), Tractor stratum (P_JOINT), REGENIE LOG10P, SAIGE (chr1 labels), GENESIS, PLINK2, BOLT .gz; backgrounds AFR,EUR, not TOTAL" || bad "reader layouts: $out"
    # QQ: the pooled file plots P_TOTAL, its lambda in lambda.tsv / lambda.txt; a --lambda-gc file (9.99, P_JOINT) printed, not used
    q1="$("${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats "${TD}/pooled.sumstats.gz" --lambda-gc "${TD}/other.lambda.txt" --per-ancestry --output-prefix "${TD}/q1" 2>&1)"; r1=$?
    [[ $r1 -eq 0 && "$(tail -1 "${TD}/q1.lambda.tsv")" == "P_TOTAL"$'\t'"$(lam P_TOTAL 1)"$'\t'600 && "$(cat "${TD}/q1.lambda.txt")" == "$(lam P_TOTAL 1)" && -s "${TD}/q1.qq.png" && -s "${TD}/q1.qq.pdf" ]] \
        && has "$q1" "P column: P_TOTAL (P_JOINT in this file is Fisher's combination, descriptive: not used)" && has "$q1" "Lambda GC passed in (${TD}/other.lambda.txt; not used): 9.99 (P_JOINT)" \
        && ok "QQ on the Fisher-headed pooled file: P_TOTAL plotted, lambda.tsv / lambda.txt hold P_TOTAL's lambda ($(lam P_TOTAL 1)); the 9.99 passed in is printed, not used" || bad "qq pooled: rc=$r1 $(cat "${TD}/q1.lambda.tsv" 2>&1) $q1"
    # QQ: a Tractor stratum's file plots P_JOINT; --p-col P_EUR plots P_EUR with its own lambda; --p-column (the other side's name) P_JOINT refused on the pooled file
    q2="$("${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats "${TD}/stratum.sumstats.gz" --output-prefix "${TD}/q2" 2>&1)"
    q3="$("${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats "${TD}/stratum.sumstats.gz" --p-col p_eur --output-prefix "${TD}/q3" 2>&1)"
    q4="$("${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats "${TD}/pooled.sumstats.gz" --p-column P_JOINT --output-prefix "${TD}/q4" 2>&1)"; r4=$?
    [[ "$(tail -1 "${TD}/q2.lambda.tsv")" == "P_JOINT"$'\t'"$(lam P_JOINT 1)"$'\t'600 && "$(tail -1 "${TD}/q3.lambda.tsv")" == "P_EUR"$'\t'"$(lam P_EUR 1)"$'\t'600 ]] \
        && [[ $r4 -ne 0 && ! -e "${TD}/q4.lambda.tsv" ]] && has "$q4" "--p-col P_JOINT: in this file P_JOINT is Fisher's combination of the strata's P_JOINT" \
        && ok "QQ: a stratum's file plots P_JOINT (lambda $(lam P_JOINT 1)), --p-col p_eur plots P_EUR (lambda $(lam P_EUR 1)); --p-column P_JOINT on the pooled file refused" || bad "qq stratum: $q2 | $q3 | $q4"
    # QQ on REGENIE: LOG10P read, lambda that of 10^-LOG10P (the same P as P_TOTAL)
    q5="$("${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats "${TD}/s.regenie" --output-prefix "${TD}/q5" 2>&1)"
    [[ "$(tail -1 "${TD}/q5.lambda.tsv")" == "LOG10P"$'\t'"$(lam P_TOTAL 1)"$'\t'600 ]] && has "$q5" "Detected format: regenie" \
        && ok "QQ on a REGENIE table: LOG10P read and converted (lambda $(lam P_TOTAL 1))" || bad "qq regenie: $q5"
    # Manhattan: pooled -> P_TOTAL with its lambda (not the passed one); stratum -> P_JOINT; --p-col P_JOINT on the pooled file refused
    m1="$("${REAL_RSCRIPT}" "${C}/bin/create_manhattan_plot.R" --sumstats "${TD}/pooled.sumstats.gz" --lambda-gc "${TD}/other.lambda.txt" --per-ancestry --output-prefix "${TD}/m1" 2>&1)"; rm1=$?
    m2="$("${REAL_RSCRIPT}" "${C}/bin/create_manhattan_plot.R" --sumstats "${TD}/stratum.sumstats.gz" --output-prefix "${TD}/m2" 2>&1)"
    m3="$("${REAL_RSCRIPT}" "${C}/bin/create_manhattan_plot.R" --sumstats "${TD}/pooled.sumstats.gz" --p-col P_JOINT --output-prefix "${TD}/m3" 2>&1)"; rm3=$?
    [[ $rm1 -eq 0 && -s "${TD}/m1.manhattan.png" && -s "${TD}/m1.manhattan.pdf" ]] && has "$m1" "P column: P_TOTAL" && has "$m1" "Lambda GC (P_TOTAL): $(lam P_TOTAL 2)" \
        && has "$m1" "Lambda GC passed in (${TD}/other.lambda.txt; not used): 9.99 (P_JOINT)" && has "$m2" "P column: P_JOINT" && has "$m2" "Lambda GC (P_JOINT): $(lam P_JOINT 2)" \
        && [[ $rm3 -ne 0 && ! -e "${TD}/m3.manhattan.png" ]] && has "$m3" "in this file P_JOINT is Fisher's combination" \
        && ok "Manhattan: pooled P_TOTAL (lambda $(lam P_TOTAL 2), the passed 9.99 only printed), stratum P_JOINT (lambda $(lam P_JOINT 2)), --p-col P_JOINT on the pooled file refused" || bad "manhattan: $m1 | $m2 | $m3"
    # Regional: loci on P_TOTAL (one: the 1e-10 variant, not the Fisher P_JOINT 'hits'), one row per background, none for TOTAL
    g1="$("${REAL_RSCRIPT}" "${C}/bin/create_regional_plots.R" --sumstats "${TD}/pooled.sumstats.gz" --output-dir "${TD}/reg" --ancestry POOLED --per-ancestry 2>&1)"; rg1=$?
    g2="$("${REAL_RSCRIPT}" "${C}/bin/create_regional_plots.R" --sumstats "${TD}/pooled.sumstats.gz" --output-dir "${TD}/reg2" --ancestry POOLED --p-col P_JOINT 2>&1)"; rg2=$?
    [[ $rg1 -eq 0 && "$(tail -n +2 "${TD}/reg/POOLED.loci.tsv" | cut -f3,7 | paste -sd'|' -)" == $'1:105000:A:G\tP_TOTAL' ]] \
        && [[ "$(cd "${TD}/reg" && ls *.regional.png | paste -sd' ' -)" == "POOLED.chr1_105000.AFR.regional.png POOLED.chr1_105000.EUR.regional.png POOLED.chr1_105000.regional.png" ]] \
        && [[ $rg2 -ne 0 ]] && has "$g2" "in this file P_JOINT is Fisher's combination" \
        && ok "regional plots on the pooled file: one locus on P_TOTAL (1:105000:A:G), AFR / EUR rows, no TOTAL row; --p-col P_JOINT refused" || bad "regional: $g1 | $(cat "${TD}/reg/POOLED.loci.tsv" 2>&1) | $g2"
    # LAMBDA_GC (Nextflow): its R script as Nextflow writes it, run with bin/ on PATH
    nf_lambda() { awk '/^    """$/ {n++; next} n == 1' "${C}/modules/local/lambda_gc/main.nf" \
                  | sed -e "s|\${sumstats}|${TD}/$1|g" -e "s|\${prefix}|${TD}/nf.$1|g" -e 's|\${task.process}|LAMBDA_GC|g' -e 's|\\\$|$|g' -e 's|\\\\|\\|g' -e 's|^    ||' > "${TD}/nf_lambda.R"
                  (cd "$TD" && PATH="${C}/bin:${PATH}" "${REAL_RSCRIPT}" nf_lambda.R 2>&1); }
    l1="$(nf_lambda pooled.sumstats.gz)"; l2="$(nf_lambda stratum.sumstats.gz)"; l3="$(nf_lambda s.regenie)"
    [[ "$(paste -sd' ' "${TD}/nf.pooled.sumstats.gz.lambda.txt" 2>/dev/null)" == "lambda_gc"$'\t'"$(lam P_TOTAL 3) n_variants"$'\t'"600 source_format"$'\t'"pooled_ivw p_col"$'\t'"P_TOTAL" ]] \
        && [[ "$(paste -sd' ' "${TD}/nf.stratum.sumstats.gz.lambda.txt" 2>/dev/null)" == "lambda_gc"$'\t'"$(lam P_JOINT 3) n_variants"$'\t'"600 source_format"$'\t'"tractor_genesis p_col"$'\t'"P_JOINT" ]] \
        && grep -qx $'p_col\tLOG10P' "${TD}/nf.s.regenie.lambda.txt" && grep -qx $'lambda_gc\t'"$(lam P_TOTAL 3)" "${TD}/nf.s.regenie.lambda.txt" \
        && ok "Nextflow LAMBDA_GC through the shared reader: pooled file P_TOTAL ($(lam P_TOTAL 3)), stratum P_JOINT ($(lam P_JOINT 3)), REGENIE LOG10P; the column in the lambda file" \
        || bad "nextflow lambda: $l1 | $l2 | $l3 | $(cat "${TD}"/nf.*.lambda.txt 2>&1)"
    # filter_gwas_results.py: the other layouts' P names (GENESIS Score.pval, BOLT P_BOLT_LMM, .gz)
    if python3 -c 'import pandas' >/dev/null 2>&1; then
        f1="$(python3 -I "${C}/bin/filter_gwas_results.py" --input "${TD}/s.genesis.tsv" --output "${TD}/fg.tsv.gz" --significant "${TD}/fg.significant.tsv" 2>&1)"
        f2="$(python3 -I "${C}/bin/filter_gwas_results.py" --input "${TD}/s.bolt.stats.gz" --output "${TD}/fb.tsv.gz" --significant "${TD}/fb.significant.tsv" 2>&1)"
        has "$f1" "P column: Score.pval" && has "$f2" "P column: P_BOLT_LMM" && [[ "$(tail -n +2 "${TD}/fg.significant.tsv" | wc -l)" -eq 1 && "$(tail -n +2 "${TD}/fb.significant.tsv" | cut -f1)" == "1:105000:A:G" ]] \
            && ok "filter_gwas_results.py: GENESIS Score.pval and BOLT P_BOLT_LMM (.gz) recognised, one hit each" || bad "filter layouts: $f1 | $f2"
    fi
else
    echo "  (real R with data.table and argparse not available: shared-reader plot checks skipped)"
fi

section "M-05: distance-based loci (500 kb, not LD-based) in filter_gwas_results.py"
if python3 -c 'import pandas' >/dev/null 2>&1; then
    TD="${W}/m05"; rm -rf "${TD:?}"; mkdir -p "$TD"
    printf 'CHR\tPOS\tID\tP_JOINT\tSTRATUM\n1\t1000000\ta\t1e-7\tEUR\n1\t1100000\tb\t1e-6\tEUR\n1\t1200000\tc\t5e-6\tEUR\n1\t3200000\td\t2e-6\tEUR\n1\t5000000\te\t0.5\tEUR\n2\t1000000\tf\t0.3\tEUR\n1\t1050000\tg\t3e-6\tAFR\n' > "${TD}/s.tsv"
    out="$(python3 -I "${C}/bin/filter_gwas_results.py" --input "${TD}/s.tsv" --output "${TD}/o.tsv.gz" --significant "${TD}/o.significant.tsv" 2>&1)"
    Lc="${TD}/o.loci.tsv"
    head -1 "$Lc" | grep -q "^## method=distance-based, not LD-based: a locus is every suggestive variant within 500 kb" && grep -qx '## window_kb=500' "$Lc" \
        && [[ "$(grep -v '^##' "$Lc" | cut -f1-4,8,9 | paste -sd'|' -)" == $'STRATUM\tLOCUS\tCHR\tINDEX_ID\tN_VARIANTS\tP_JOINT|AFR\tAFR:1\t1\tg\t1\t3e-06|EUR\tEUR:1\t1\ta\t3\t1e-07|EUR\tEUR:2\t1\td\t1\t2e-06' ]] \
        && ok "three EUR variants within 200 kb + one 2 Mb away: two EUR loci (index a, d), the AFR variant its own locus; header states the window and 'distance-based'" || bad "loci: $(cat "$Lc")"
    [[ "$(zcat "${TD}/o.tsv.gz" | grep -v "^##" | awk -F'\t' 'NR > 1 {print $3 ":" $6 ":" $8}' | sort | paste -sd' ' -)" == "a:EUR:1:True b:EUR:1:False c:EUR:1:False d:EUR:2:True g:AFR:1:True" ]] \
        && ok "the variant list carries LOCUS, LOCUS_INDEX and IS_INDEX" || bad "variant list: $(zcat "${TD}/o.tsv.gz")"
    out="$(python3 -I "${C}/bin/filter_gwas_results.py" --input "${TD}/s.tsv" --output "${TD}/w.tsv.gz" --significant "${TD}/w.significant.tsv" --window-kb 50 2>&1)"
    [[ "$(grep -vc '^##' "${TD}/w.loci.tsv")" -eq 6 ]] && grep -qx '## window_kb=50' "${TD}/w.loci.tsv" && ok "--window-kb 50: each EUR variant its own locus" || bad "window 50: $(cat "${TD}/w.loci.tsv")"
    # SP-3 (1 Dec 2026): a survival (or binary) table lists a variant only through a testable test: P_JOINT by TESTABLE_JOINT,
    # P_TOTAL by TESTABLE_TOTAL; how many were left out in the log and the locus table. A quantitative table: not filtered
    { printf '## model=survival\nCHR\tPOS\tID\tP_JOINT\tP_TOTAL\tTESTABLE_JOINT\tTESTABLE_TOTAL\tSTRATUM\n'
      printf '1\t1000000\ta\t1e-9\t1e-9\t1\t1\tEUR\n1\t3000000\tb\t1e-8\t1e-8\t0\t1\tEUR\n2\t1000000\tc\t2e-6\t2e-6\t1\t0\tEUR\n3\t1000000\td\t3e-6\t3e-6\t0\t0\tEUR\n4\t1000000\te\t0.5\t0.5\t0\t0\tEUR\n'; } > "${TD}/f.tsv"
    out="$(python3 -I "${C}/bin/filter_gwas_results.py" --input "${TD}/f.tsv" --output "${TD}/f.tsv.gz" --significant "${TD}/f.significant.tsv" 2>&1)"
    out2="$(python3 -I "${C}/bin/filter_gwas_results.py" --input "${TD}/f.tsv" --output "${TD}/t.tsv.gz" --significant "${TD}/t.significant.tsv" --p-col P_TOTAL 2>&1)"
    sed 's/^## model=survival/## model=quantitative/' "${TD}/f.tsv" > "${TD}/q.tsv"
    out3="$(python3 -I "${C}/bin/filter_gwas_results.py" --input "${TD}/q.tsv" --output "${TD}/q.tsv.gz" --significant "${TD}/q.significant.tsv" 2>&1)"
    [[ "$(zcat "${TD}/f.tsv.gz" | grep -v "^##" | awk -F'\t' 'NR > 1 {print $3}' | paste -sd, -)" == "a,c" && "$(awk -F'\t' 'NR > 1 {print $3}' "${TD}/f.significant.tsv" | paste -sd, -)" == "a" ]] \
        && has "$out" "Validity floor: applied (survival trait): a variant is listed only when TESTABLE_JOINT = 1; left out as untestable: 2 suggestive, 1 genome-wide significant" \
        && grep -qx '## n_excluded_untestable=2' "${TD}/f.loci.tsv" && grep -q '^## validity_floor=applied (survival trait)' "${TD}/f.loci.tsv" \
        && [[ "$(zcat "${TD}/t.tsv.gz" | grep -v "^##" | awk -F'\t' 'NR > 1 {print $3}' | paste -sd, -)" == "a,b" ]] && has "$out2" "a variant is listed only when TESTABLE_TOTAL = 1; left out as untestable: 2 suggestive, 0 genome-wide significant" \
        && [[ "$(zcat "${TD}/q.tsv.gz" | grep -v "^##" | awk -F'\t' 'NR > 1 {print $3}' | paste -sd, -)" == "a,b,c,d" ]] && has "$out3" "Validity floor: not applied (model quantitative: the floor concerns survival and binary traits)" \
        && ok "SP-3 filter_gwas_results.py: survival, P_JOINT by TESTABLE_JOINT (b, d out: 2 suggestive, 1 significant, counted in the log and the locus table), --p-col P_TOTAL by TESTABLE_TOTAL; quantitative: not filtered" \
        || bad "filter floor: $out | $out2 | $out3"
fi
grep -q 'path("${prefix}.loci.tsv"),        emit: loci' "${C}/modules/local/gwas_filter/main.nf" && ok "Nextflow GWAS_FILTER emits the locus table" || bad "module loci"

section "CP-22: STEP 2 reads the bundle's strata, checks them disjoint and complete, writes POOLED.ivw_descriptive"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR,AAC "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: stratum AAC (STRATA_LIST) is not in ${C}/data/handoff/ancestry/strata.tsv (it has: AFR,AMR,EUR,MIX; or POOLED, the whole cohort)" \
    && ok "a stratum the bundle's strata.tsv does not have: refused" || bad "unknown stratum: rc=$rc $(tail -2 <<< "$out")"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1 \
   && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"; then
    e2e() { rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results/run_record" "${C:?}/results/gwas" "${C:?}/logs"
            out="$(cd /tmp && env "${SITE[@]}" TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$@" "$L" 2>&1)"
            RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
            CX="$(awk -F'\t' 'NR > 1 && $1 == "combine" {print $14}' "${RD}/trace.tsv")"; CL="$(cat "${C}"/logs/combine_os_*.out 2>/dev/null)"; }
    rm -rf "${C:?}/results"
    e2e
    grep -q $'^STRATA_LIST\tAFR,AMR,EUR,MIX\tbundle$' "${RD}/params.tsv" && ok "STRATA_LIST unset: the bundle's strata (AFR,AMR,EUR,MIX), set_by bundle in params.tsv" || bad "default strata: $(grep STRATA_LIST "${RD}/params.tsv")"
    P="${C}/results/gwas/os/POOLED.ivw_descriptive.sumstats.gz"
    [[ "$CX" == 0 ]] && has "$CL" "Strata disjoint: AFR,AMR,EUR,MIX (8 samples)" && [[ -s "$P" && ! -e "${C}/results/gwas/os/POOLED.sumstats.gz" ]] \
        && [[ "$(zcat "$P" | grep '^## \(strata\|strata_skipped\|backgrounds\|covariates\)=' | paste -sd'|' -)" == "## strata=AFR,AMR,EUR,MIX|## strata_skipped=none|## backgrounds=EUR|## covariates=sex,age_at_diagnosis,wbc_dx_log10,cyto_risk,PC1,PC2,PC3,PC4,PC5,mrd_level" ]] \
        && ok "four strata: disjoint, all 22 chromosomes each, pooled into POOLED.ivw_descriptive.sumstats.gz with ## strata= / strata_skipped= / backgrounds= / covariates=" || bad "pooled: CX=$CX $(zcat "$P" 2>&1 | head -5) $CL"
    # 30 Nov 2026: STEP 2 plots each analysed stratum's QQ and files its lambda GC (results and run record)
    LG="${C}/results/gwas/os/lambda_gc.tsv"
    [[ "$(awk -F'\t' 'NR > 1 {print $2 ":" $3 ":" $4 ":" $5}' "$LG" 2>/dev/null | paste -sd, -)" == "AFR:P_JOINT:1:22,AMR:P_JOINT:1:22,EUR:P_JOINT:1:22,MIX:P_JOINT:1:22" ]] \
        && [[ -s "${C}/results/gwas/os/qq/EUR.P_JOINT.qq.png" && -s "${C}/results/gwas/os/qq/EUR.P_JOINT.lambda.txt" ]] && has "$CL" "QQ os / EUR: no P_TOTAL column in" \
        && grep -q $'^os\tEUR\tP_JOINT\t1\t22\t' "${RD}/lambda_gc.tsv" && grep -qx '## Genomic inflation (lambda GC)' "${RD}/summary.md" && grep -qF '| os | EUR | P_JOINT | 1 | 22 |' "${RD}/summary.md" \
        && ok "STEP 2: a QQ plot per analysed stratum (qq/<S>.P_JOINT.qq.png), lambda GC in results/gwas/os/lambda_gc.tsv, the run record's lambda_gc.tsv and summary.md; no P_TOTAL: said so" \
        || bad "qq/lambda: $(cat "$LG" 2>&1) $(grep -i 'qq\|lambda' <<< "$CL" | head -5)"
    e2e STRATA_LIST=EUR,AFR,AMR FAKE_SKIP_STRATUM=AFR FAKE_TOTAL=1
    [[ "$CX" == 0 ]] && has "$CL" "Stratum AFR: skipped on every chromosome (below MIN_STRATUM_N); not pooled" && grep -qx '## strata=EUR,AMR' <<< "$(zcat "$P")" && grep -qx '## strata_skipped=AFR' <<< "$(zcat "$P")" \
        && ok "a stratum skipped below MIN_STRATUM_N: left out, and named in ## strata_skipped=" || bad "skipped stratum: CX=$CX $(zcat "$P" 2>&1 | head -3)"
    [[ "$(awk -F'\t' 'NR > 1 {print $2 ":" $3}' "$LG" | paste -sd, -)" == "EUR:P_JOINT,EUR:P_TOTAL,AMR:P_JOINT,AMR:P_TOTAL" && -s "${C}/results/gwas/os/qq/AMR.P_TOTAL.qq.png" ]] \
        && ok "... with P_TOTAL in the tables: P_JOINT and P_TOTAL plotted and their lambdas filed, for the analysed strata only (not the skipped AFR)" || bad "qq P_TOTAL: $(cat "$LG")"
    # SP-3 (1 Dec 2026): STEP 2 counts, per stratum and the pooled file, the variants below LEAD_SNP_P and those only through an
    # untestable test (lead_snps_floor.tsv; the run record's lead_snps.tsv and summary.md). A table without '## model=': NA
    FT="${C}/results/gwas/os/lead_snps_floor.tsv"
    [[ "$(head -1 "$FT" 2>/dev/null)" == $'trait\tstratum\tmodel\tp_col\tthreshold\tn_below\tn_untestable\tn_listed' ]] \
        && grep -qx $'os\tEUR\tunknown\tP_TOTAL\t1e-5\t0\tNA\t0' "$FT" && grep -qx $'os\tEUR\tunknown\tP_JOINT\t1e-5\t0\tNA\t0' "$FT" && ! grep -q $'\tAFR\t' "$FT" \
        && grep -qx '## Lead SNPs and the validity floor (SP-3)' "${RD}/summary.md" && grep -qF '| os | EUR | unknown | P_TOTAL < 1e-5 | 0 | NA | 0 |' "${RD}/summary.md" \
        && ok "SP-3 STEP 2: lead_snps_floor.tsv per analysed stratum (not the skipped AFR) and P column; a table without '## model=' not filtered (NA); summary.md's lead-SNP section" || bad "floor counts: $(cat "$FT" 2>&1) $(grep -A6 'Lead SNPs and the validity' "${RD}/summary.md")"
    e2e STRATA_LIST=EUR,AMR FAKE_LEADS=1
    [[ "$CX" == 0 ]] && grep -qx $'os\tEUR\tsurvival\tP_TOTAL\t1e-5\t2\t1\t1' "$FT" && grep -qx $'os\tEUR\tsurvival\tP_JOINT\t1e-5\t2\t1\t1' "$FT" \
        && grep -qx $'os\tAMR\tsurvival\tP_TOTAL\t1e-5\t2\t1\t1' "$FT" && grep -q $'^os\tPOOLED.ivw_descriptive\tsurvival\tP_TOTAL\t1e-5\t' "$FT" \
        && grep -qF '| os | EUR | survival | P_TOTAL < 1e-5 | 2 | 1 | 1 |' "${RD}/summary.md" && [[ "$(grep -c $'^os\t' "${RD}/lead_snps.tsv")" -eq 5 ]] \
        && ok "SP-3 STEP 2, a survival table: chr1's lead testable, chr2's not: 2 below, 1 left out, 1 listed per stratum and P column; the pooled file's P_TOTAL row; lead_snps.tsv and summary.md" \
        || bad "floor counts survival: CX=$CX $(cat "$FT" 2>&1) $(tail -5 <<< "$CL")"
    PL="$(zcat "$P" | grep '^##')"
    grep -qx '## model=survival' <<< "$PL" && grep -q '^## se_source=SE_TOTAL / SE_<anc>: the model SE (an input table has no SE_P_\* columns' <<< "$PL" && grep -q '^## validity_floor=' <<< "$PL" \
        && [[ "$(zcat "$P" | awk -F'\t' '/^##/ {next} !h {h = 1; for (i = 1; i <= NF; i++) { if ($i == "TESTABLE_TOTAL") c = i; if ($i == "ID") d = i }; next} $d == "2:100" {print $c}')" == 0 ]] \
        && ok "SP-3 / SP-4 in STEP 2's pooled file: '## model=survival', '## se_source=' (these stub tables have no SE_P_*: the model SE, said so), TESTABLE_TOTAL 0 where a stratum's was" || bad "pooled flags: $PL"
    e2e STRATA_LIST=EUR,AFR,AMR FAKE_NO_OUTPUT=AMR
    [[ "$CX" == 1 ]] && has "$CL" "ERROR: stratum AMR: no results for 22 chromosome(s): chr1 chr2" \
        && ok "one stratum's chromosome files gone: STEP 2 exits non-zero naming the stratum (no silent continue)" || bad "missing stratum: CX=$CX $CL"
    e2e STRATA_LIST=EUR,AFR FAKE_SKIP_STRATUM=AFR
    [[ "$CX" == 0 ]] && has "$CL" "POOLED not written: 1 stratum(s) analysed (EUR); pooling needs two" && [[ ! -e "$P" ]] \
        && ok "one stratum left: no POOLED file, and the log says why" || bad "single stratum: CX=$CX $CL"
    printf 'S001\n' >> "${C}/results/strata/AFR.samples.txt"
    e2e STRATA_LIST=EUR,AFR SKIP_PCAIR=true
    [[ "$CX" == 1 ]] && has "$CL" "ERROR: strata not disjoint: 1 sample(s); e.g. EUR and AFR share S001" \
        && ok "an overlapping samples.txt pair halts STEP 2 with 'strata not disjoint'" || bad "overlap: CX=$CX $CL"
    rm -rf "${C:?}/results/strata"; mkdir -p "${C}/logs"
    jid="$(pcair STRUCTURE_SOURCE=compute)"
    [[ "$(cat "${C}/results/strata/EUR.samples.txt" 2>/dev/null | paste -sd, -)" == "S001,S002,S003" && -s "${C}/results/strata/MIX.samples.txt" ]] \
        && ok "STRUCTURE_SOURCE=compute: results/strata/<S>.samples.txt written from strata.tsv too" || bad "compute strata: $(ls "${C}/results/strata" 2>&1)"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
else
    echo "  (real R with data.table and optparse, or real .rds files in the stub bundle, not available: CP-22 end-to-end checks skipped)"
fi

section "CP-20: MR-MEGA axes = min(K-2, MRMEGA_PCS) from the strata with sumstats"
M="${C}/slurm/submit_mrmega.sh"; GD="${C}/results/gwas/os"
rm -rf "${C:?}/results"; mkdir -p "$GD"
for s in EUR AFR AMR; do echo x | gzip > "${GD}/${s}.sumstats.gz"; done
out="$(cd /tmp && DRY_RUN=1 bash "$M" os 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "MR-MEGA os: K=3 pc_axes=1 (min(K-2, MRMEGA_PCS=3))" && has "$out" "strata with sumstats: AFR,AMR,EUR; without: MIX" \
    && ok "three stratum files: the dry run logs K=3 pc_axes=1" || bad "K=3: $out"
echo x | gzip > "${GD}/MIX.sumstats.gz"; out4="$(cd /tmp && DRY_RUN=1 bash "$M" os 2>&1)"; out4b="$(cd /tmp && DRY_RUN=1 MRMEGA_PCS=1 bash "$M" os 2>&1)"
has "$out4" "K=4 pc_axes=2" && has "$out4b" "K=4 pc_axes=1 (min(K-2, MRMEGA_PCS=1))" && ok "K=4: pc_axes 2, capped at MRMEGA_PCS=1 when set" || bad "K=4: $out4 / $out4b"
rm -f "${GD}/AMR.sumstats.gz" "${GD}/MIX.sumstats.gz"
out="$(cd /tmp && DRY_RUN=1 bash "$M" os 2>&1)"
has "$out" "MR-MEGA os: K=2 pc_axes=0: fixed-effect meta-analysis, not MR-MEGA" && ok "two stratum files: pc_axes=0 and the fixed-effect caveat" || bad "K=2: $out"
rm -f "${GD}/AFR.sumstats.gz"
out="$(cd /tmp && DRY_RUN=1 bash "$M" os 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "MR-MEGA os: excluded: K=1 < pc_axes + 2 = 2" && ok "one stratum file: the trait is logged as excluded" || bad "K=1: rc=$rc $out"
out="$(cd /tmp && DRY_RUN=1 STRATA_LIST=EUR,AFR bash "$M" os 2>&1)"
has "$out" "strata with sumstats: EUR; without: AFR" && ok "STRATA_LIST limits the strata counted" || bad "strata list: $out"
rm -rf "${C:?}/results"
out="$(cd /tmp && env "${SITE[@]}" RUN_MRMEGA=true "$L" --dry-run 2>&1)"
mm="$(grep '\[DRY-RUN\] MR-MEGA' <<< "$out")"
[[ "$(wc -l <<< "$mm")" -eq 3 ]] && grep -q 'MR-MEGA mrd_level: sbatch .*--dependency=afterok:dry15 .*submit_mrmega.sh mrd_level' <<< "$mm" \
    && ok "RUN_MRMEGA=true: one MR-MEGA job per trait (three since 11 Dec 2026, D1), each after its own combine job" || bad "mrmega dry: $mm"
out="$(cd /tmp && env "${SITE[@]}" MRMEGA_PCS=0 "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: MRMEGA_PCS=0; use a whole number >= 1" && ok "MRMEGA_PCS outside 1, 2, ...: refused" || bad "MRMEGA_PCS=0: rc=$rc"

section "B-05: switches checked against their domains at launch; RUN_LABEL; PC_SCALE; MIX_RETAIN"
out="$(cd /tmp && env "${SITE[@]}" MAC_MIN=abc "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: MAC_MIN=abc; use a whole number >= 1" && ! grep -q '\[DRY-RUN\]' <<< "$out" \
    && ok "MAC_MIN=abc --dry-run: refused before any sbatch" || bad "MAC_MIN=abc: rc=$rc $(tail -2 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" PC_SCALE=global MIX_RETAIN=no KIN_THRESH=0 GXG_PRUNE_MODE=all "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: PC_SCALE=global; use stratum or cohort" && has "$out" "REFUSED: MIX_RETAIN=no; use true or false" \
    && has "$out" "REFUSED: KIN_THRESH=0; use a number > 0" && has "$out" "REFUSED: GXG_PRUNE_MODE=all; use conditional, variant or pair" \
    && ok "every switch outside its domain is named, all at once" || bad "domains: rc=$rc $out"
pa="$(cd /tmp && env "${SITE[@]}" MAC_MIN=20 RUN_LABEL=a "$L" --dry-run 2>&1)"; pb="$(cd /tmp && env "${SITE[@]}" MAC_MIN=30 RUN_LABEL=b "$L" --dry-run 2>&1)"
ta="$(sed -n '/^params.tsv (dry run: not written):$/,/^end of params.tsv$/p' <<< "$pa")"; tb="$(sed -n '/^params.tsv (dry run: not written):$/,/^end of params.tsv$/p' <<< "$pb")"
d="$(diff <(echo "$ta") <(echo "$tb") | grep '^[<>]')"
has "$pa" "Results:   ${C}/results/a (RUN_LABEL=a)" && has "$pb" "Results:   ${C}/results/b (RUN_LABEL=b)" && [[ "$(wc -l <<< "$d")" -eq 2 ]] \
    && grep -q $'^<   MAC_MIN\t20\tenvironment$' <<< "$d" && grep -q $'^>   MAC_MIN\t30\tenvironment$' <<< "$d" \
    && ok "MAC_MIN=20 RUN_LABEL=a vs MAC_MIN=30 RUN_LABEL=b: results/a and results/b; params.tsv differs in exactly one row" || bad "labels: $d"
out="$(cd /tmp && env "${SITE[@]}" RUN_LABEL=gwas "$L" --dry-run 2>&1)"; rc=$?; out2="$(cd /tmp && env "${SITE[@]}" "RUN_LABEL=a b" "$L" --dry-run 2>&1)"; rc2=$?
[[ $rc -eq 2 && $rc2 -eq 2 ]] && has "$out" "RUN_LABEL=gwas is the name of a results folder" && has "$out2" "REFUSED: RUN_LABEL=a b; use letters, digits" \
    && ok "RUN_LABEL: one plain folder name, not a results folder's name" || bad "bad labels: $rc $rc2"
out="$(cd /tmp && env "${SITE[@]}" MIX_RETAIN=false "$L" --dry-run 2>&1)"
has "$out" "Strata:    AFR AMR EUR" && ! grep -q 'GWAS .* / MIX' <<< "$out" && ok "MIX_RETAIN=false: MIX left out of the default strata" || bad "MIX out: $(grep Strata <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" MIX_RETAIN=false STRATA_LIST=EUR,MIX "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "REFUSED: STRATA_LIST names MIX, but MIX_RETAIN=false" && ok "... and refused when STRATA_LIST names it" || bad "MIX listed: rc=$rc"
if [[ -n "${REAL_RSCRIPT}" ]] && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"; then
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR,AFR TRAITS_LIST=os RUN_LABEL=mac30 MAC_MIN=30 FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"
    RD="$(ls -d "${C}"/results/mac30/run_record/*/ 2>/dev/null | head -1)"; RD="${RD%/}"
    [[ -s "${C}/results/mac30/gwas/os/POOLED.ivw_descriptive.sumstats.gz" && -s "${C}/results/mac30/gwas/os/EUR/chr1.run_counts.tsv" && -s "${C}/results/pcair/EUR.phenotypes.with_pcs.tsv" ]] \
        && [[ ! -e "${C}/results/gwas" && ! -e "${C}/results/run_record" ]] && grep -q $'^run_label\tmac30$' "${RD}/run_info.tsv" && grep -q -- '--mac_min 30 ' "${C}"/logs/gwas_os_EUR_*_1.out \
        && ok "RUN_LABEL=mac30: GWAS, pooled file and run record under results/mac30/; the structure stays shared in results/pcair" || bad "label run: $(ls "${C}/results" "${C}/results/mac30" 2>&1)"
    out="$(cd /tmp && DRY_RUN=1 PC_SCALE=cohort bash "$G" EUR os survival 2>&1)"
    has "$out" "--phenotype ${C}/results/pcair/cohort.phenotypes.with_pcs.tsv" && ok "PC_SCALE=cohort: a stratum's GWAS reads the cohort PCs" || bad "PC_SCALE=cohort: $(grep phenotype <<< "$out")"
    out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1)"
    has "$out" "--phenotype ${C}/results/pcair/EUR.phenotypes.with_pcs.tsv" && ok "PC_SCALE=stratum (default): its within-stratum PCs" || bad "PC_SCALE default: $(grep phenotype <<< "$out")"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
fi

section "CP-17 correctness: the adapter itself on toy Tractor files (survival; runs here without GENESIS)"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    out="$("${REAL_RSCRIPT}" "${C}/tests/test_tractor_model.R" 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && ok "tests/test_tractor_model.R: $(tail -1 <<< "$out") (minor-allele MAC, stratum gate, Cox score test == coxph's)" || bad "test_tractor_model.R: $out"
    TD="${W}/cp17"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 60 AFR,EUR na_rows=5 >/dev/null
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 "$@" 2>&1); }
    out="$(ad --sample_include toy.samples.txt --output_prefix out/chr22)"; rc=$?
    O="${TD}/out/chr22.tractor_genesis.genomic_order.tsv.gz"
    [[ $rc -eq 0 ]] && has "$out" "Complete cases: 115 of 120 joined samples; 5 dropped for a missing os_time / os_event / sex / age_at_diagnosis value" \
        && [[ "$(zcat "$O" | grep -v '^##' | head -1 | cut -f1-8)" == $'STRATUM\tCHR\tPOS\tID\tREF\tALT\tN\tMAC_STRATUM' ]] \
        && [[ "$(zcat "$O" | grep -v '^##' | awk -F'\t' 'NR > 1 && $7 != 115' | wc -l)" -eq 0 ]] \
        && grep -qx $'n_null\t115' "${TD}/out/chr22.run_counts.tsv" && grep -qx $'n_failed\t0' "${TD}/out/chr22.run_counts.tsv" \
        && ok "5 rows with NA os_time: reported and dropped before the fit; N 115 on every row, no failed test; STRATUM is the first column" || bad "toy run: rc=$rc $(tail -5 <<< "$out")"
    [[ "$(zcat "$O" | grep -v '^##' | awk -F'\t' 'NR > 1 && $11 == "NA"' | wc -l)" -eq 0 ]] && ok "no all-NA rows: every toy variant has a P_JOINT" || bad "NA rows: $(zcat "$O" | awk -F'\t' '$11 == "NA"' | head -2)"
    head -100 "${TD}/toy.samples.txt" > "${TD}/keep100.txt"
    out="$(ad --sample_include keep100.txt --output_prefix out100/chr22)"
    has "$out" "samples sample_include: 120 -> 100" && grep -qx $'n_null\t95' "${TD}/out100/chr22.run_counts.tsv" \
        && ok "--sample_include (the stratum's samples.txt): 120 -> 100 joined, 95 complete cases" || bad "sample_include: $(grep -i 'sample_include\|n_null' <<< "$out")"
    "${REAL_RSCRIPT}" -e 'ids <- readLines(commandArgs(TRUE)[1]); ids <- ids[ids != "T0007"]; m <- diag(0.5, length(ids)); dimnames(m) <- list(ids, ids); saveRDS(m, commandArgs(TRUE)[2])' "${TD}/toy.samples.txt" "${TD}/kin.rds"
    out="$(ad --kinship kin.rds --output_prefix outk/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "sample T0007 missing from GRM kin.rds (1 joined sample(s) are not in it: T0007)" && ! has "$out" "subscript out of bounds" && ! has "$out" "Fitting null model" \
        && ok "a sample absent from the GRM: 'sample T0007 missing from GRM', before any fit (no subscript error)" || bad "grm missing: rc=$rc $(tail -3 <<< "$out")"
    grep -q 'CMD+=(--sample_include "${SAMPLE_INCLUDE}")' "${C}/slurm/submit_gwas_array.sh" && ok "submit_gwas_array.sh passes results/strata/<S>.samples.txt as --sample_include" || bad "gwas array sample_include"
    # 17 Nov 2026: the end-of-induction landmark (eoi_day 2 for all, NA for T0010), the MRD-stratified Cox, the REDIAL subset
    awk -F'\t' 'BEGIN {OFS = "\t"} NR > 1 {$17 = ($3 == "T0010") ? "NA" : 2} {print}' "${TD}/toy.phenotypes.tsv" > "${TD}/toy_lm.phenotypes.tsv"
    NB="$(awk -F'\t' 'NR > 1 && $7 != "NA" && $8 != "NA" && $17 != "NA" && $7 + 0 <= 2' "${TD}/toy_lm.phenotypes.tsv" | wc -l)"
    out="$(ad --phenotype toy_lm.phenotypes.tsv --time_origin eoi --output_prefix outlm/chr22)"; rc=$?
    [[ $rc -eq 0 && "$NB" -gt 0 ]] && has "$out" "Time origin: end of induction (os_time - eoi_day); left out ${NB} with os_time at or before eoi_day, 1 without eoi_day" \
        && grep -qx $'n_null\t'"$((115 - NB - 1))" "${TD}/outlm/chr22.run_counts.tsv" \
        && grep -qP "^landmark_eoi\tTOY\tos\t22\t120\t$((120 - NB - 1))\t" "${TD}"/qc/accounting.d/*.tsv \
        && grep -qx "## time_origin=end_of_induction (os_time - eoi_day; left out: ${NB} with os_time at or before eoi_day, 1 without eoi_day)" <<< "$(zcat "${TD}/outlm/chr22.tractor_genesis.genomic_order.tsv.gz" | head -10)" \
        && ok "--time_origin eoi: ${NB} children with os_time <= eoi_day and 1 without eoi_day left out and counted (accounting row, '## time_origin'); N $((115 - NB - 1))" \
        || bad "landmark: rc=$rc NB=$NB $(grep -i 'time origin\|error' <<< "$out")"
    out="$(ad --cox_strata mrd_level --output_prefix outcs/chr22)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "Cox baseline stratified on mrd_level" && grep -qx $'n_null\t115' "${TD}/outcs/chr22.run_counts.tsv" \
        && grep -q '^## method=.*baseline stratified on mrd_level$' <<< "$(zcat "${TD}/outcs/chr22.tractor_genesis.genomic_order.tsv.gz" | head -10)" \
        && ok "--cox_strata mrd_level: one baseline per MRD level, named in '## method'; N 115" || bad "cox strata: rc=$rc $(tail -3 <<< "$out")"
    out="$(ad --sample_subset study_group=REDIAL --output_prefix outss/chr22)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "Sample subset study_group=REDIAL: 120 -> 60 joined samples" && grep -qx $'n_null\t57' "${TD}/outss/chr22.run_counts.tsv" \
        && grep -qx '## sample_subset=study_group=REDIAL' <<< "$(zcat "${TD}/outss/chr22.tractor_genesis.genomic_order.tsv.gz" | head -10)" \
        && grep -qP '^sample_subset\tTOY\tos\t22\t120\t60\t' "${TD}"/qc/accounting.d/*.tsv \
        && ok "--sample_subset study_group=REDIAL: 120 -> 60 joined, 57 complete cases; accounting row and '## sample_subset'" || bad "subset: rc=$rc $(tail -3 <<< "$out")"
    # 17 Nov 2026 (A): a categorical covariate (cyto_risk, text) is refused unless declared; declared, it
    # is 0/1 indicators against the reference level, written above the table and filed in qc/
    out="$(ad --covariates sex,age_at_diagnosis,cyto_risk --output_prefix outfx0/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "covariate cyto_risk is not numeric" && has "$out" "FACTOR_COVARIATES=cyto_risk:<reference level>" \
        && ok "an undeclared text covariate (cyto_risk): refused, naming FACTOR_COVARIATES" || bad "undeclared factor: rc=$rc $(tail -2 <<< "$out")"
    out="$(ad --factor_covariates cyto_risk:favorable --output_prefix outfx/chr22)"; rc=$?
    H="$(zcat "${TD}/outfx/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^##')"
    [[ $rc -eq 0 ]] && grep -qx '## covariates=sex,age_at_diagnosis,cyto_risk_neutral,cyto_risk_unfavorable' <<< "$H" \
        && grep -qx '## factor_covariates=cyto_risk:favorable -> cyto_risk_neutral,cyto_risk_unfavorable' <<< "$H" \
        && grep -qP '^factor_covariates\tTOY\tos\t22\t115\t115\t0\t0/1 indicators: cyto_risk \(reference favorable, n=\d+\): cyto_risk_neutral n=\d+, cyto_risk_unfavorable n=\d+' "${TD}"/qc/accounting.d/*.tsv \
        && ok "--factor_covariates cyto_risk:favorable: two indicators (neutral, unfavorable), '## factor_covariates=' and a sample-accounting row with the counts" || bad "factor: rc=$rc $H"
    # 18 Nov 2026: study_group:@largest = the level with the most analysed samples, named in the header
    out="$(ad --factor_covariates cyto_risk:favorable,study_group:@largest --output_prefix outfl/chr22)"; rc=$?
    H="$(zcat "${TD}/outfl/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^## factor_covariates=')"
    [[ $rc -eq 0 ]] && grep -qxP '## factor_covariates=cyto_risk:favorable -> cyto_risk_neutral,cyto_risk_unfavorable; study_group:(COG \(largest\) -> study_group_REDIAL|REDIAL \(largest\) -> study_group_COG)' <<< "$H" \
        && grep -qP '^factor_covariates\t.*study_group \(reference (COG|REDIAL) \(largest\), n=\d+\)' "${TD}"/qc/accounting.d/*.tsv \
        && ok "--factor_covariates study_group:@largest: reference chosen from the data and named '(largest)' in the header and the accounting row" || bad "largest: rc=$rc $H $(tail -2 <<< "$out")"
    out="$("${REAL_RSCRIPT}" -e 'source(commandArgs(TRUE)[1]); d <- data.frame(g = c("b","b","a","a","c",NA,"b")); r <- expand_factor_covariates(d, c(g = "@largest")); t <- expand_factor_covariates(data.frame(g = c("b","a")), c(g = "@largest")); cat(r$header, "|", t$header, "\n")' "${C}/bin/qc_assert.R" 2>&1)"
    [[ "$out" == "g:b (largest) -> g_a,g_c | g:a (largest) -> g_b " ]] && ok "expand_factor_covariates @largest: the most frequent level (b, 3 of 6; NA not counted); a tie goes to the first alphabetically" || bad "largest unit: $out"
    out="$(ad --factor_covariates cyto_risk:none --output_prefix outfx2/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "reference level 'none' is not a value of cyto_risk" && ok "a reference level absent from the analysed samples: refused" || bad "bad ref: rc=$rc"
    # E: --variant_include tests only the listed variants; a chromosome with none writes header-only tables
    zcat "${TD}/out/chr22.tractor_genesis.genomic_order.tsv.gz" | grep -v '^##' | awk -F'\t' 'NR == 4 || NR == 9 {print $4}' > "${TD}/inc.txt"; echo "9:1:A:G" >> "${TD}/inc.txt"
    out="$(ad --variant_include inc.txt --output_prefix outvi/chr22)"; rc=$?
    V="${TD}/outvi/chr22.tractor_genesis.genomic_order.tsv.gz"
    [[ $rc -eq 0 && "$(zcat "$V" | grep -v '^##' | tail -n +2 | cut -f4 | paste -sd, -)" == "$(head -2 "${TD}/inc.txt" | paste -sd, -)" ]] && has "$out" "2 of the 3 listed variant(s) are on this chromosome" \
        && grep -qx $'variant_include_found\t2' "${TD}/outvi/chr22.run_counts.tsv" \
        && grep -qx '## variant_include=inc.txt (3 listed)' <<< "$(zcat "$V")" && ok "--variant_include: only the 2 listed variants on this chromosome tested; '## variant_include='" || bad "variant include: rc=$rc $(zcat "$V" 2>&1 | head -12)"
    echo "1:5:A:G" > "${TD}/inc0.txt"
    out="$(ad --variant_include inc0.txt --output_prefix outvi0/chr22)"; rc=$?
    V="${TD}/outvi0/chr22.tractor_genesis.genomic_order.tsv.gz"
    [[ $rc -eq 0 && "$(zcat "$V" | grep -v '^##' | wc -l)" -eq 1 ]] && [[ "$(zcat "$V" | grep -v '^##' | cut -f1-4)" == $'STRATUM\tCHR\tPOS\tID' ]] && grep -qx $'status\tok' "${TD}/outvi0/chr22.run_counts.tsv" \
        && ok "--variant_include with none on this chromosome: status ok, a header-only table (the combine step still finds 22)" || bad "variant include none: rc=$rc $(zcat "$V" 2>&1 | head -3)"
    # D: GxG counts survival from the landmark, in the subset, with the factor covariates (as the GWAS)
    GX="${W}/gxg"; rm -rf "${GX:?}"; mkdir -p "${GX}/out"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_plink.R" "${GX}/toy" 60 40 >/dev/null 2>&1
    awk -F'\t' 'BEGIN {OFS = "\t"} NR == 1 {print $0, "eoi_day"; next} {print $0, (NR % 7 == 0 ? "NA" : 0.5)}' "${GX}/toy.phenotypes.tsv" > "${GX}/ph.tsv"
    { printf 'CHR\tPOS\tID\tP\n'; awk 'NR <= 4 {printf "%s\t%s\t%s\t1e-6\n", $1, $4, $2}' "${GX}/toy.bim"; } > "${GX}/ss.tsv"
    out="$(cd "$GX" && GWAS_QC_DIR="${GX}/qc" "${REAL_RSCRIPT}" "${C}/bin/run_gxg_interaction.R" --sumstats ss.tsv --no_default_loci --geno toy --phenotype ph.tsv \
           --trait os --model survival --time_col os_time --event_col os_event --time_origin eoi --eoi_col eoi_day --sample_subset protocol=P1 \
           --covariates sex,age_at_diagnosis --factor_covariates cyto_risk:favorable --min_stratum_n 5 --output_prefix out/os --threads 1 2>&1)"; rc=$?
    NS="$(awk -F'\t' 'NR > 1 && $9 == "P1"' "${GX}/ph.tsv" | wc -l)"
    [[ $rc -eq 0 ]] && has "$out" "Sample subset protocol=P1: 63 -> ${NS} samples" && has "$out" "Time origin: end of induction (os_time - eoi_day); left out 0 with os_time at or before eoi_day," \
        && grep -qP '^time_origin\tend_of_induction \(os_time - eoi_day; left out: ' "${GX}/out/os.gxg.analysis.tsv" && grep -qP '^covariates\tsex,age_at_diagnosis,cyto_risk_neutral,cyto_risk_unfavorable$' "${GX}/out/os.gxg.analysis.tsv" \
        && grep -qP '^gxg_landmark_eoi\t' "${GX}"/qc/accounting.d/*.tsv \
        && ok "run_gxg_interaction.R --time_origin eoi --sample_subset --factor_covariates: subset counted, landmark applied and counted, os.gxg.analysis.tsv says so" || bad "gxg landmark: rc=$rc $(tail -4 <<< "$out")"
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: CP-17 adapter checks skipped)"
fi

section "CP-17 performance: chunks in parallel, one null per stratum x trait, no Cox null without the GRM"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/cp17p"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 60 AFR,EUR >/dev/null
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --chunk_size 7 "$@" 2>&1); }
    o1="$(ad --threads 1 --output_prefix t1/chr22)"; o4="$(ad --threads 4 --output_prefix t4/chr22)"
    cmp="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1]); b <- fread(commandArgs(TRUE)[2])
            num <- names(a)[sapply(a, is.numeric)]; d <- max(abs(as.matrix(a[, ..num]) - as.matrix(b[, ..num])), na.rm = TRUE)
            cat(identical(dim(a), dim(b)) && identical(is.na(a), is.na(b)) && identical(a$ID, b$ID) && d <= 1e-10, "\n")' \
            "${TD}/t1/chr22.tractor_genesis.genomic_order.tsv.gz" "${TD}/t4/chr22.tractor_genesis.genomic_order.tsv.gz" 2>&1)"
    has "$o4" "Chunks: 9 | threads: 4" && [[ "$cmp" == "TRUE " ]] && ok "--threads 4 (9 chunks of 7, forked) gives the --threads 1 results to 1e-10" || bad "threads: $cmp $(grep -i 'chunk\|error' <<< "$o4")"
    oa="$(ad --null_model_rds cache/null_model.rds --output_prefix c/chr22)"; ob="$(ad --null_model_rds cache/null_model.rds --output_prefix c/chr21)"
    has "$oa" "null saved to cache/null_model.rds" && has "$ob" "null loaded from cache/null_model.rds" && ! has "$ob" "Fitted Cox" \
        && ok "--null_model_rds: the first chromosome fits and saves the null, the second logs 'null loaded'" || bad "null cache: $(grep null <<< "$ob")"
    oc="$(ad --null_model_rds cache/null_model.rds --covariates sex --output_prefix c/chr20)"
    has "$oc" "was fitted on other samples or settings: refitting" && ok "... a cache fitted with other covariates is not reused" || bad "stale cache: $(grep null <<< "$oc")"
    "${REAL_RSCRIPT}" -e 'ids <- readLines(commandArgs(TRUE)[1]); m <- diag(0.5, length(ids)); dimnames(m) <- list(ids, ids); saveRDS(m, commandArgs(TRUE)[2])' "${TD}/toy.samples.txt" "${TD}/kin.rds"
    if ! "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("coxme", quietly = TRUE))' >/dev/null 2>&1; then
        out="$(ad --kinship kin.rds --output_prefix k/chr22)"; rc=$?
        [[ $rc -ne 0 ]] && has "$out" "coxme required for a Cox null with a GRM" && ok "no coxme, with a GRM: exits non-zero, 'coxme required'" || bad "coxme stop: rc=$rc"
        out="$(ad --kinship kin.rds --allow_unrelated_cox --output_prefix k2/chr22)"; rc=$?
        [[ $rc -eq 0 ]] && has "$out" "WARNING: --allow_unrelated_cox and no coxme: the Cox null is fitted WITHOUT the GRM" && ok "... and runs, saying so, with --allow_unrelated_cox" || bad "allow_unrelated_cox: rc=$rc"
    fi
    out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1)"
    has "$out" "--null_model_rds ${C}/results/gwas/os/EUR/null_model.rds" && ok "submit_gwas_array.sh: one null cache per stratum x trait (results/gwas/<trait>/<S>/null_model.rds)" || bad "gwas null cache arg"
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: CP-17 performance checks skipped)"
fi

section "B-01: a one-ancestry stratum (k = 1) through the adapter, no hapcount file"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/b01"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/eur" 120 40 EUR >/dev/null; rm -f "${TD}/eur.hapcount.EUR.txt.gz"
    out="$(cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix eur --phenotype eur.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum EUR --min_stratum_n 50 --chromosome 22 --output_prefix out/chr22 2>&1)"; rc=$?
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1])
            cat(identical(unique(a$STRATUM), "EUR"), names(a)[1], length(setdiff(grep("^BETA_[A-Za-z0-9]+$", names(a), value = TRUE), "BETA_TOTAL")), identical(a$P_JOINT, a$P_EUR), unique(a$DF_JOINT), "\n")' \
            "${TD}/out/chr22.tractor_genesis.genomic_order.tsv.gz" 2>&1)"
    [[ $rc -eq 0 && "$chk" == "TRUE STRATUM 1 TRUE 1 " ]] && has "$out" "EUR: (one ancestry: hapcount 2 for every sample), eur.dosage.EUR.txt.gz" && ! grep -qi "hapcount file\|no hapcount" <<< "$out" \
        && ok "EUR-only toy stratum: STRATUM=EUR first, one BETA_EUR/SE_EUR/P_EUR set, P_JOINT identical to P_EUR (1 df), no hapcount file needed" || bad "k=1: rc=$rc chk=$chk $(tail -3 <<< "$out")"
fi

section "SPA, joint refit, ACAT, validity floor, --assoc_model standard | tractor (30 Nov 2026; docs/methods/SPA_CORRECTION.md)"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/spa"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 160 60 AFR,EUR >/dev/null
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --mac_min 3 "$@" 2>&1); }
    out="$(ad --output_prefix d/chr22)"; rc=$?
    O="${TD}/d/chr22.tractor_genesis.genomic_order.tsv.gz"; H="$(zcat "$O" | grep '^##')"; HDR="$(zcat "$O" | grep -v '^##' | head -1)"
    [[ $rc -eq 0 ]] && grep -qx '## assoc_model=tractor (local-ancestry terms + one dose per ancestry; and the total-dose test)' <<< "$H" \
        && grep -q '^## spa=retrospective SPA (SPAmix-local: .*given each background.s allele count: double saddlepoint) for |z| >= 2, its normal approximation below; P_\*_NORMAL = the model-based normal p (diagnostic only)$' <<< "$H" \
        && grep -q '^## p_joint=score test; below 1e-04 (two or more dose terms) replaced by the likelihood-ratio refit (coxph; Firth when .* < 10 events' <<< "$H" \
        && grep -qx '## validity_floor=TESTABLE_\* = 1 when MAC >= 20 and >= 1 expected events among the minor-allele carriers (carriers x events / N; the observed count is EV_CARRIER_\*); flags only, no p-value is changed' <<< "$H" \
        && [[ "$(tr '\t' ' ' <<< "$HDR" | sed 's/.* I2 //')" == "P_JOINT_SCORE P_JOINT_METHOD P_JOINT_ACAT P_TOTAL_NORMAL P_AFR_NORMAL P_EUR_NORMAL EV_CARRIER_TOTAL EV_CARRIER_AFR EV_CARRIER_EUR TESTABLE_TOTAL TESTABLE_AFR TESTABLE_EUR TESTABLE_JOINT SE_P_TOTAL SE_P_AFR SE_P_EUR BETA_AFR_EXACT SE_AFR_EXACT P_AFR_EXACT BETA_EUR_EXACT SE_EUR_EXACT P_EUR_EXACT BETA_TOTAL_EXACT SE_TOTAL_EXACT P_TOTAL_EXACT P_JOINT_LRT_EXACT P_HET_EXACT P_PH_AFR P_PH_EUR P_PH_TOTAL P_PH_GLOBAL REFIT_N_EVENTS_CARRIER REFIT_METHOD" ]] \
        && grep -qx $'assoc_model\ttractor' "${TD}/d/chr22.run_counts.tsv" && grep -qx $'spa_method\tretrospective' "${TD}/d/chr22.run_counts.tsv" && grep -qP '^n_spa\t\d+$' "${TD}/d/chr22.run_counts.tsv" \
        && ok "default (tractor, survival): '## assoc_model / spa / p_joint / validity_floor', the correction columns after I2 (TESTABLE_JOINT and SE_P_*, 1 Dec 2026), then the exact-refit columns (10 Dec 2026), the counts in run_counts.tsv" || bad "spa default: rc=$rc $(tail -3 <<< "$out") | $H"
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1])
            sc <- a$P_JOINT_METHOD == "score"; one <- a$DF_JOINT == 1 & !is.na(a$DF_JOINT)
            cat(all(a$P_JOINT[sc] == a$P_JOINT_SCORE[sc], na.rm = TRUE), all(a$P_JOINT_METHOD %in% c("score", "1df", "spa_1df", "lrt", "firth_lrt", NA)),
                all(abs(a$P_TOTAL_NORMAL - 2 * pnorm(-abs(a$BETA_TOTAL / a$SE_TOTAL))) < 1e-12, na.rm = TRUE), all(a$TESTABLE_TOTAL %in% 0:1), "\n")' "$O" 2>&1)"
    [[ "$chk" == "TRUE TRUE TRUE TRUE " ]] && ok "every row: P_JOINT is the score p where P_JOINT_METHOD says score; P_TOTAL_NORMAL = 2 Phi(-|BETA_TOTAL / SE_TOTAL|); TESTABLE 0/1" || bad "rows: $chk"
    # SP-4 (1 Dec 2026): SE_P_* is the SE that gives back the reported (corrected) p, |BETA| / qnorm(1 - P/2); the model SE
    # where there is none (BETA 0, P 1); SP-3: TESTABLE_JOINT is 1 only when every dose term the joint test tests is testable
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1])
            ok1 <- function(b, se, p, sem) { k <- !is.na(b) & !is.na(p) & b != 0 & p > 0 & p < 1
                     c(all(abs(2 * pnorm(-abs(b[k] / se[k])) / p[k] - 1) < 1e-6), all(se[!is.na(b) & !is.na(p) & (b == 0 | p >= 1)] == sem[!is.na(b) & !is.na(p) & (b == 0 | p >= 1)]),
                       sum(k) > 0) }
            sp <- a$P_TOTAL != a$P_TOTAL_NORMAL & !is.na(a$P_TOTAL)
            two <- a$DF_JOINT == 2 & !is.na(a$DF_JOINT)
            cat(all(ok1(a$BETA_TOTAL, a$SE_P_TOTAL, a$P_TOTAL, a$SE_TOTAL)), all(ok1(a$BETA_AFR, a$SE_P_AFR, a$P_AFR, a$SE_AFR)), all(ok1(a$BETA_EUR, a$SE_P_EUR, a$P_EUR, a$SE_EUR)),
                sum(sp) > 0 && any(abs(a$SE_P_TOTAL[sp] - a$SE_TOTAL[sp]) > 1e-9),
                all(a$TESTABLE_JOINT[two] == as.integer(a$TESTABLE_AFR[two] == 1L & a$TESTABLE_EUR[two] == 1L), na.rm = TRUE), all(a$TESTABLE_JOINT %in% c(0L, 1L, NA)), "\n")' "$O" 2>&1)"
    [[ "$chk" == "TRUE TRUE TRUE TRUE TRUE TRUE " ]] \
        && ok "SP-4: SE_P_TOTAL / SE_P_AFR / SE_P_EUR give back each reported P (2 Phi(-|BETA / SE_P|) = P), and differ from the model SE where the saddlepoint moved P; SP-3: TESTABLE_JOINT = every tested dose term testable" || bad "se_p / testable_joint: $chk"
    out="$(ad --spa_method none --joint_refit_p 0 --output_prefix n/chr22)"; rc=$?
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1])
            cat(identical(a$P_TOTAL, a$P_TOTAL_NORMAL), identical(a$P_AFR, a$P_AFR_NORMAL), identical(a$P_EUR, a$P_EUR_NORMAL), all(a$P_JOINT == a$P_JOINT_SCORE | a$DF_JOINT == 1, na.rm = TRUE), "\n")' \
            "${TD}/n/chr22.tractor_genesis.genomic_order.tsv.gz" 2>&1)"
    [[ $rc -eq 0 && "$chk" == "TRUE TRUE TRUE TRUE " ]] && grep -q '^## spa=none: normal approximation$' <<< "$(zcat "${TD}/n/chr22.tractor_genesis.genomic_order.tsv.gz")" \
        && ok "--spa_method none --joint_refit_p 0: every P is its P_*_NORMAL and P_JOINT the score test (the corrections off, nothing else changes)" || bad "spa none: rc=$rc $chk"
    out="$(ad --joint_refit_p 1 --output_prefix r/chr22)"; rc=$?
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1]); k <- a$DF_JOINT >= 2 & !is.na(a$P_JOINT_SCORE)
            cat(sum(k) > 0, all(a$P_JOINT_METHOD[k] %in% c("lrt", "firth_lrt", "firth_lrt (ML failed)")), any(a$P_JOINT[k] != a$P_JOINT_SCORE[k]), sum(k), "\n")' \
            "${TD}/r/chr22.tractor_genesis.genomic_order.tsv.gz" 2>&1)"
    NR="$(awk '{print $4}' <<< "$chk")"
    [[ $rc -eq 0 && "$chk" == "TRUE TRUE TRUE ${NR} " ]] && grep -qx $'n_joint_refit\t'"${NR}" "${TD}/r/chr22.run_counts.tsv" \
        && ok "--joint_refit_p 1: every 2-df P_JOINT (${NR}) is replaced by the refit (lrt / firth_lrt), the score p kept in P_JOINT_SCORE; n_joint_refit ${NR}" || bad "refit all: rc=$rc $chk $(tail -2 <<< "$out")"
    # the layered rule (10 Dec 2026): --refit_screen_p 1 refits every tested variant exactly; the screen's columns do not move
    out="$(ad --refit_screen_p 1 --output_prefix x/chr22)"; rc=$?
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages({library(data.table); library(survival)}); a <- fread(commandArgs(TRUE)[1]); d <- fread(commandArgs(TRUE)[2])
            old <- names(d)[seq_len(match("SE_P_EUR", names(d)))]; same <- identical(as.list(a[, ..old]), as.list(d[, ..old]))
            ok <- a$DF_JOINT == 2 & !is.na(a$DF_JOINT); sc <- grepl("^screened", a$REFIT_METHOD)
            ph <- c(a$P_PH_AFR, a$P_PH_EUR, a$P_PH_GLOBAL); ph <- ph[!is.na(ph)]
            cat(same, sum(ok) > 0, all(sc[ok]), all(!is.na(a$BETA_AFR_EXACT[ok] + a$BETA_EUR_EXACT[ok])), length(ph) > 0 && all(ph >= 0 & ph <= 1),
                all(!grepl("FAILED", a$REFIT_METHOD)), !any(grepl("[\"\x27#]", a$REFIT_METHOD)), sum(sc), "\n")' "${TD}/x/chr22.tractor_genesis.genomic_order.tsv.gz" "$O" 2>&1)"
    NX="$(awk '{print $8}' <<< "$chk")"
    [[ $rc -eq 0 && "$chk" == "TRUE TRUE TRUE TRUE TRUE TRUE TRUE ${NX} " ]] && grep -qx $'n_exact_refit\t'"${NX}" "${TD}/x/chr22.run_counts.tsv" \
        && grep -qP '^n_exact_warned\t\d+$' "${TD}/x/chr22.run_counts.tsv" \
        && grep -q '^## exact_refit=layered: every variant is screened with its calibrated p-values' <<< "$(zcat "${TD}/x/chr22.tractor_genesis.genomic_order.tsv.gz")" \
        && ok "--refit_screen_p 1: every 2-df variant refitted (coxph / Firth), *_EXACT filled, P_PH_* in [0, 1], no quote or # in REFIT_METHOD (read.table-safe), the screen's columns identical to the default run's; n_exact_refit ${NX}, n_exact_warned" || bad "exact all: rc=$rc $chk $(tail -2 <<< "$out")"
    out="$(ad --assoc_model standard --output_prefix s/chr22)"; rc=$?
    S="${TD}/s/chr22.tractor_genesis.genomic_order.tsv.gz"
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1]); b <- fread(commandArgs(TRUE)[2]); m <- fread(commandArgs(TRUE)[3])
            cat(paste(names(a), collapse = " "), "|", identical(a$P_TOTAL, b$P_TOTAL[match(a$ID, b$ID)]), !is.unsorted(m$P_TOTAL, na.rm = TRUE), "\n")' \
            "$S" "$O" "${TD}/s/chr22.tractor_genesis.tsv.gz" 2>&1)"
    [[ $rc -eq 0 && "$chk" == "STRATUM CHR POS ID REF ALT N MAC_STRATUM EAF BETA_TOTAL SE_TOTAL P_TOTAL P_TOTAL_NORMAL EV_CARRIER_TOTAL TESTABLE_TOTAL SE_P_TOTAL BETA_TOTAL_EXACT SE_TOTAL_EXACT P_TOTAL_EXACT P_PH_TOTAL REFIT_N_EVENTS_CARRIER REFIT_METHOD | TRUE TRUE " ]] \
        && grep -q '^## method=standard GWAS: total-dose 1-df score test, no local-ancestry term; null: Cox' <<< "$(zcat "$S")" && grep -qx $'assoc_model\tstandard' "${TD}/s/chr22.run_counts.tsv" \
        && has "$out" "Main results (sorted by P_TOTAL)" \
        && ok "--assoc_model standard: the total-dose columns only, P_TOTAL identical to the tractor run's, main file sorted on P_TOTAL, '## method=standard GWAS'" || bad "standard: rc=$rc $chk"
    for f in s:STD1 s:STD2; do mkdir -p "${TD}/meta"; done
    zcat "$S" | sed 's/^TOY\t/STD1\t/' | gzip > "${TD}/meta/STD1.sumstats.gz"; zcat "$S" | sed 's/^TOY\t/STD2\t/' | gzip > "${TD}/meta/STD2.sumstats.gz"
    out="$(cd "$TD" && "${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir meta --strata STD1,STD2 --output meta/POOLED.gz 2>&1)"; rc=$?
    [[ $rc -eq 0 && -s "${TD}/meta/POOLED.gz" ]] && ok "meta_analyze_strata.R pools --assoc_model standard tables (no P_JOINT column)" || bad "meta standard: rc=$rc $(tail -3 <<< "$out")"
    # SP-4: the pooled file weights each stratum by its SE_P_TOTAL (two copies of one stratum: pooled SE = SE_P / sqrt 2), says so in
    # '## se_source='; SP-3: the pooled TESTABLE_TOTAL is 1 only when every stratum estimate in it is
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1]); m <- fread(commandArgs(TRUE)[2]); i <- match(m$ID, a$ID)
            k <- !is.na(m$SE_TOTAL)
            cat(sum(k) > 0, all(abs(m$SE_TOTAL[k] - a$SE_P_TOTAL[i][k] / sqrt(2)) < 1e-9), all(m$TESTABLE_TOTAL[k] == a$TESTABLE_TOTAL[i][k]), "\n")' "$S" "${TD}/meta/POOLED.gz" 2>&1)"
    MH="$(zcat "${TD}/meta/POOLED.gz" | grep '^##')"
    [[ "$chk" == "TRUE TRUE TRUE " ]] && grep -q '^## se_source=SE_P_TOTAL / SE_P_<anc>: each stratum is weighted by the SE that agrees with its reported (corrected) p' <<< "$MH" \
        && grep -q '^## validity_floor=TESTABLE_TOTAL / TESTABLE_<anc> = 1 when every stratum estimate pooled into it is testable' <<< "$MH" && grep -qx '## model=survival' <<< "$MH" \
        && ok "SP-4 pooled file: each stratum weighted by its SE_P_TOTAL (two copies: pooled SE = SE_P / sqrt 2), '## se_source='; SP-3: pooled TESTABLE_TOTAL, '## validity_floor=', '## model=survival'" || bad "pooled se_p: $chk | $MH"
    zcat "$S" | sed 's/^TOY\t/STD3\t/' | awk -F'\t' -v OFS='\t' '/^##/ {print; next} !h {h = 1; for (i = 1; i <= NF; i++) if ($i == "SE_P_TOTAL") c = i} {NF = c - 1; print}' | gzip > "${TD}/meta/STD3.sumstats.gz"
    out="$(cd "$TD" && "${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir meta --strata STD1,STD3 --output meta/OLD.gz 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "NOTE: not every stratum has SE_P_* columns ( STD3 ): the model SE is used for all" \
        && grep -q '^## se_source=SE_TOTAL / SE_<anc>: the model SE (an input table has no SE_P_\* columns' <<< "$(zcat "${TD}/meta/OLD.gz")" \
        && ok "SP-4 pooled file: a stratum table without SE_P_* (written before 1 Dec 2026): the model SE for every stratum, said in the log and '## se_source='" || bad "pooled old: rc=$rc $(tail -3 <<< "$out")"
    out="$(ad --assoc_model bogus --output_prefix x/chr22)"; rc=$?; out2="$(ad --spa_method saddle --output_prefix x/chr22)"; rc2=$?
    [[ $rc -ne 0 && $rc2 -ne 0 ]] && has "$out" "--assoc_model must be tractor or standard (got 'bogus')" && has "$out2" "--spa_method must be retrospective, empirical or none (got 'saddle')" \
        && ok "an unknown --assoc_model or --spa_method: refused, named" || bad "bad options: $rc $rc2"
    out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1)"
    has "$out" "--assoc_model tractor --spa_method retrospective --spa_cutoff 2 --joint_refit_p 1e-4 --firth_events_min 10 --valid_mac_min 20 --valid_events_min 1 --refit_screen_p 1e-4" \
        && ok "submit_gwas_array.sh passes ASSOC_MODEL, SPA_METHOD, SPA_CUTOFF, JOINT_REFIT_P, FIRTH_EVENTS_MIN, VALID_MAC_MIN, VALID_EVENTS_MIN, REFIT_SCREEN_P (settings file)" || bad "gwas args: $(grep -o -- '--assoc_model.*' <<< "$out")"
    out="$(cd /tmp && DRY_RUN=1 JOINT_REFIT=false ASSOC_MODEL=standard bash "$G" EUR os survival 2>&1)"
    has "$out" "--assoc_model standard" && has "$out" "--joint_refit_p 0 " && ok "ASSOC_MODEL=standard, JOINT_REFIT=false: --assoc_model standard --joint_refit_p 0" || bad "gwas args off: $(grep -o -- '--assoc_model.*' <<< "$out")"
    out="$(cd /tmp && env "${SITE[@]}" ASSOC_MODEL=bogus SPA_METHOD=saddle "$L" --dry-run 2>&1)"; rc=$?
    [[ $rc -eq 2 ]] && has "$out" "REFUSED: ASSOC_MODEL=bogus; use tractor or standard" && has "$out" "REFUSED: SPA_METHOD=saddle; use retrospective, empirical or none" \
        && ok "launcher: ASSOC_MODEL / SPA_METHOD outside their domains refused before anything is queued" || bad "launcher domains: rc=$rc $(grep REFUSED <<< "$out")"
    # REFIT_SCREEN_P (11 Dec 2026): 0 is its off value (it has no on/off switch of its own), so 0 to 1 is accepted and
    # anything else refused at launch (before, 0 was refused and 5 let through to fail in every array task)
    out="$(cd /tmp && env "${SITE[@]}" REFIT_SCREEN_P=5 "$L" --dry-run 2>&1)"; rc=$?
    out2="$(cd /tmp && env "${SITE[@]}" REFIT_SCREEN_P=-1 "$L" --dry-run 2>&1)"; rc2=$?
    out3="$(cd /tmp && env "${SITE[@]}" REFIT_SCREEN_P=0 "$L" --dry-run 2>&1)"; rc3=$?
    out4="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"; rc4=$?
    # BINARY_ANALYSIS is derived only when a binary trait runs: SB declares one (this study has none since 11 Dec 2026, D1)
    out5="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" "$L" --dry-run 2>&1)"; rc5=$?
    [[ $rc -eq 2 && $rc2 -eq 2 && $rc3 -eq 0 && $rc4 -eq 0 && $rc5 -eq 0 ]] && has "$out" "REFUSED: REFIT_SCREEN_P=5; use a number from 0 to 1 (0 = off)" \
        && has "$out2" "REFUSED: REFIT_SCREEN_P=-1; use a number from 0 to 1 (0 = off)" && ! has "$out3" "REFUSED" \
        && grep -qP '^  REFIT_SCREEN_P\t0\tenvironment$' <<< "$out3" && grep -qP '^  SURVIVAL_ANALYSIS\t.*no GRM \(.*; no exact refit \(REFIT_SCREEN_P=0\)\)' <<< "$out3" \
        && grep -qP '^  SURVIVAL_ANALYSIS\t.*exact refit \(coxph; Firth below FIRTH_EVENTS_MIN=10 carrier events\) of each variant whose smallest calibrated p is below REFIT_SCREEN_P=1e-4.*exact refit with coxme on the GRM below REFIT_SCREEN_P=1e-4' <<< "$out4" \
        && grep -qP '^  BINARY_ANALYSIS\t.*exact refit \(glm; Firth below FIRTH_EVENTS_MIN=10 carrier cases\) .* below REFIT_SCREEN_P=1e-4.*no exact refit with a GRM either' <<< "$out5" \
        && ok "launcher: REFIT_SCREEN_P=0 (off) accepted, 5 and -1 refused before anything is queued; SURVIVAL_ANALYSIS / BINARY_ANALYSIS (a binary trait declared: SB, since 11 Dec 2026, D1) say whether and from which p the exact refit runs" \
        || bad "REFIT_SCREEN_P domain: rc=$rc/$rc2/$rc3/$rc4/$rc5 $(grep -h 'REFUSED\|SURVIVAL_ANALYSIS\|BINARY_ANALYSIS' <<< "$out$out2$out3$out5" | head -4)"
    out="$(cd /tmp && DRY_RUN=1 REFIT_SCREEN_P=0 bash "$G" EUR os survival 2>&1)"
    has "$out" "--refit_screen_p 0 " && ok "REFIT_SCREEN_P=0: the GWAS task passes --refit_screen_p 0 (the refit off)" || bad "gwas refit off: $(grep -o -- '--refit_screen_p [^ ]*' <<< "$out")"
    out="$("${REAL_RSCRIPT}" "${C}/tests/sim/check_vectorised.R" 2>&1)"
    [[ "$out" == "vectorised == cox_ops " ]] && ok "tests/sim: the simulations' vectorised Cox score and information equal cox_ops (so the calibration tables are the pipeline's statistic)" || bad "sim vectorised: $out"
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: SPA adapter checks skipped)"
fi

section "Relatives in the survival traits (GW-11; per-analysis sets, seeded tie-break, the auto switch: 1 Dec 2026)"
# The settings, the task command lines and the launch (no R needed)
out="$(SETTINGS_FILE=none bash -c 'source "$1/bin/run_record.sh"; printf "%s|%s|%s|%s" "$(rr_default SURVIVAL_RELATEDNESS)" "$(rr_default SURVIVAL_KIN_THRESH)" "$(rr_default SURVIVAL_REMOVED_WARN_SHARE)" "$(rr_default SURVIVAL_TIE_SEED)"' _ "$C")"
o2="$(bash -c 'source "$1/bin/run_record.sh"; printf "%s|%s|%s|%s" "$(rr_default SURVIVAL_RELATEDNESS)" "$(rr_default SURVIVAL_KIN_THRESH)" "$(rr_default SURVIVAL_REMOVED_WARN_SHARE)" "$(rr_default SURVIVAL_TIE_SEED)"' _ "$C")"
[[ "$out" == "unrelated|0.0884|0.05|20261201" && "$o2" == "auto|0.0884|0.05|20261201" ]] \
    && ok "built-in SURVIVAL_RELATEDNESS unrelated, this study's settings auto; SURVIVAL_KIN_THRESH 0.0884, SURVIVAL_REMOVED_WARN_SHARE 0.05, SURVIVAL_TIE_SEED 20261201 (a fixed default)" || bad "defaults: $out / $o2"
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1)"; rc=$?
cmd="$(grep '^\[DRY-RUN\] Rscript' <<< "$out")"
[[ $rc -eq 0 ]] && has "$cmd" "--survival_relatedness auto --relatedness_decision ${C}/results/relatedness/unrelated.counts.tsv --unrelated_keep ${C}/results/relatedness/unrelated.EUR.kept.txt --unrelated_kinship ${C}/results/pcair/cohort.pcrelate.kinship.rds --unrelated_kin_thresh 0.0884 --kinship ${C}/results/pcair/cohort.pcrelate.grm.rds " \
    && has "$out" "[DRY-RUN] QC gate: bin/qc_gate.sh --require pcair_pc_merge,duplicates_removed,unrelated_set --dir" \
    && has "$out" "Relatives: SURVIVAL_RELATEDNESS=auto: decided when the adapter runs, from step 1a's ${C}/results/relatedness/unrelated.counts.tsv (analysis EUR)" \
    && ok "survival task (auto, this study): both inputs, this analysis's unrelated set (unrelated.EUR.kept.txt) with its kinship AND the GRM, and step 1a's decision table; its gate requires unrelated_set" || bad "auto task: rc=$rc $out"
out="$(cd /tmp && DRY_RUN=1 SURVIVAL_RELATEDNESS=unrelated KINSHIP=/nonexistent/grm.rds bash "$G" AFR os survival 2>&1)"; rc=$?
cmd="$(grep '^\[DRY-RUN\] Rscript' <<< "$out")"
[[ $rc -eq 0 ]] && has "$cmd" "--survival_relatedness unrelated --relatedness_decision ${C}/results/relatedness/unrelated.counts.tsv --unrelated_keep ${C}/results/relatedness/unrelated.AFR.kept.txt --unrelated_kinship " \
    && ! has "$cmd" "--kinship " && ! has "$out" "WARNING" && has "$out" "[DRY-RUN] QC gate: bin/qc_gate.sh --require pcair_pc_merge,duplicates_removed,unrelated_set --dir" \
    && ok "survival task with SURVIVAL_RELATEDNESS=unrelated: no GRM (KINSHIP, even a missing one, is not read), this stratum's set (unrelated.AFR.kept.txt) and the decision table" || bad "unrelated task: rc=$rc $out"
out="$(cd /tmp && DRY_RUN=1 SURVIVAL_RELATEDNESS=frailty bash "$G" EUR os survival 2>&1)"
cmd="$(grep '^\[DRY-RUN\] Rscript' <<< "$out")"
has "$cmd" "--kinship ${C}/results/pcair/cohort.pcrelate.grm.rds --survival_relatedness frailty " && ! has "$cmd" "--unrelated" && ! has "$cmd" "--relatedness_decision" \
    && has "$out" "[DRY-RUN] QC gate: bin/qc_gate.sh --require pcair_pc_merge,duplicates_removed --dir" \
    && ok "survival task with SURVIVAL_RELATEDNESS=frailty: the GRM and --survival_relatedness frailty (the adapter then requires coxme), no unrelated set, no step 1a gate" || bad "frailty task: $out"
same=1
a="$(cd /tmp && DRY_RUN=1 SURVIVAL_RELATEDNESS=auto bash "$G" EUR mrd_level quantitative 2>&1)"; b="$(cd /tmp && DRY_RUN=1 SURVIVAL_RELATEDNESS=frailty BINARY_RELATEDNESS=unrelated SURVIVAL_KIN_THRESH=0.0442 SURVIVAL_TIE_SEED=5 bash "$G" EUR mrd_level quantitative 2>&1)"
[[ "$a" == "$b" ]] && has "$a" "--kinship ${C}/results/pcair/cohort.pcrelate.grm.rds --het_flags " && ! has "$a" "_relatedness" && ! has "$a" "--unrelated" && ! has "$a" "--relatedness_decision" \
    && has "$a" "[DRY-RUN] QC gate: bin/qc_gate.sh --require pcair_pc_merge,duplicates_removed --dir" || same=0
a="$(cd /tmp && DRY_RUN=1 SURVIVAL_RELATEDNESS=auto bash "$G" EUR mrd binary 2>&1)"; b="$(cd /tmp && DRY_RUN=1 SURVIVAL_RELATEDNESS=frailty bash "$G" EUR mrd binary 2>&1)"
[[ "$a" == "$b" ]] && ! has "$a" "--survival_relatedness" || same=0
[[ $same == 1 ]] && ok "quantitative tasks: the GRM, no relatedness option, the structure gate only, whatever SURVIVAL_ / BINARY_RELATEDNESS, SURVIVAL_KIN_THRESH or SURVIVAL_TIE_SEED say; a binary task never reads SURVIVAL_RELATEDNESS" || bad "quantitative / binary tasks changed"
# the binary traits' wiring (a binary trait declared: SB, since this study has none after 11 Dec 2026, D1)
out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" "$L" --dry-run 2>&1)"; rc=$?
sb="$(grep '\[DRY-RUN\]' <<< "$out")"
[[ $rc -eq 0 ]] && grep -q "^  \[DRY-RUN\] unrelated sets (survival / binary traits): sbatch .*--dependency=afterok:dry1 --output=${C}/logs/unrelated_set_%j.out .*${C}/slurm/submit_unrelated_set.sh auto auto$" <<< "$sb" \
    && [[ "$(grep -c 'GWAS \(efs\|os\) (survival) / .*--dependency=afterok:dry1:dry2 ' <<< "$sb")" -eq 8 && "$(grep -c 'GWAS mrd (binary) / .*--dependency=afterok:dry1:dry2 ' <<< "$sb")" -eq 4 ]] \
    && [[ "$(grep -c 'GWAS mrd_level (quantitative) / .*--dependency=afterok:dry1 ' <<< "$sb")" -eq 4 ]] \
    && grep -qP '^  SURVIVAL_RELATEDNESS\tauto\tsettings$' <<< "$out" && grep -qP '^  SURVIVAL_TIE_SEED\t20261201\tsettings$' <<< "$out" \
    && grep -qP '^  SURVIVAL_ANALYSIS\tstep 1a chooses an unrelated set within each analysis \(each stratum, and POOLED\).*SURVIVAL_TIE_SEED=20261201.*; per analysis the primary model is Cox \(coxph\) on that set, no GRM .*when at most SURVIVAL_REMOVED_WARN_SHARE=0.05 of its candidates leave it, else the Cox frailty model \(coxme\) on the GRM, everyone .*no joint-test refit.*\tderived$' <<< "$out" \
    && has "$out" "STEP 1a: Submitting the unrelated set of each analysis for the survival traits (SURVIVAL_RELATEDNESS=auto) and the binary traits (BINARY_RELATEDNESS=auto), kinship > 0.0884, seed 20261201" \
    && grep -qP '^  BINARY_RELATEDNESS\tauto\tsettings$' <<< "$out" \
    && grep -qP '^  BINARY_ANALYSIS\tstep 1a.s unrelated set of each analysis .*; per analysis the primary model is logistic regression \(the GENESIS null without the GRM\) on that set .*else the GENESIS logistic mixed model with the GRM, everyone .*P_JOINT the score test, uncorrected.*\tderived$' <<< "$out" \
    && ok "launch with a binary trait declared (auto; SB, a test-local settings file, since 11 Dec 2026, D1): step 1a after step 0, for the survival and binary traits; the 8 survival and 4 binary arrays wait on both, the 4 quantitative ones on step 0 only; params.tsv: SURVIVAL_ and BINARY_RELATEDNESS auto, SURVIVAL_TIE_SEED, SURVIVAL_ANALYSIS and BINARY_ANALYSIS (the rule and what the GRM routes lack)" || bad "launch: rc=$rc $(grep -i 'unrelated\|SURVIVAL' <<< "$out" | head -5)"
out="$(cd /tmp && env "${SITE[@]}" ARM=survival_frailty "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" ARM=survival_unrelated "$L" --dry-run 2>&1)"; rc2=$?
[[ $rc -eq 0 && $rc2 -eq 0 ]] && ! has "$out" "WARNING" && has "$out" "Traits:    efs os" && has "$out" "results/survival_frailty (RUN_LABEL=survival_frailty)" \
    && grep -qP '^  SURVIVAL_RELATEDNESS\tfrailty\tarm:survival_frailty$' <<< "$out" && grep -qP '^  SURVIVAL_ANALYSIS\tthe Cox frailty model \(coxme\) on the GRM, everyone' <<< "$out" \
    && ! grep -q 'unrelated sets (survival / binary traits): sbatch' <<< "$out" && has "$out" "STEP 1a: no unrelated set (SURVIVAL_RELATEDNESS=frailty" \
    && [[ "$(grep -c 'GWAS \(efs\|os\) (survival) / .*--dependency=afterok:dry1 ' <<< "$out")" -eq 8 ]] && grep -qx 'ARM_ALL = mrd_pos,mrd_neg' "${C}/config/gwas_settings.txt" \
    && has "$o2" "results/survival_unrelated (RUN_LABEL=survival_unrelated)" && grep -qP '^  SURVIVAL_RELATEDNESS\tunrelated\tarm:survival_unrelated$' <<< "$o2" \
    && grep -q 'unrelated sets (survival / binary traits): sbatch' <<< "$o2" \
    && ok "the model auto did not choose stays available: ARM=survival_frailty (coxme on the GRM, everyone, no step 1a, results/survival_frailty/) and ARM=survival_unrelated (Cox on each analysis's set, results/survival_unrelated/); neither in ARM_ALL" || bad "arms: rc=$rc/$rc2 $(grep -i 'REFUSED\|WARNING\|STEP 1a\|SURVIVAL_REL' <<< "$out$o2")"
out="$(cd /tmp && env "${SITE[@]}" SURVIVAL_RELATEDNESS=frailty "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" SURVIVAL_RELATEDNESS=frailty RUN_LABEL=frailty_check "$L" --dry-run 2>&1)"; rc2=$?
o3="$(cd /tmp && env "${SITE[@]}" SURVIVAL_RELATEDNESS=frailty TRAITS_LIST=mrd_level "$L" --dry-run 2>&1)"; rc3=$?
[[ $rc -eq 2 && $rc2 -eq 0 && $rc3 -eq 0 ]] && has "$out" "REFUSED: SURVIVAL_RELATEDNESS=frailty, but this study's primary analysis is auto (${C}/config/gwas_settings.txt): run it as an arm (ARM=survival_frailty" \
    && has "$o2" "results/frailty_check (RUN_LABEL=frailty_check)" && ! has "$o3" "STEP 1a" && ! grep -q 'SURVIVAL_ANALYSIS' <<< "$o3" \
    && ok "SURVIVAL_RELATEDNESS other than the settings file's: refused without a RUN_LABEL (it would overwrite the primary), accepted with one; no survival or binary trait: nothing to refuse, no step 1a" || bad "frailty label: $rc/$rc2/$rc3 $(grep REFUSED <<< "$out$o2$o3")"
out="$(cd /tmp && env "${SITE[@]}" SURVIVAL_RELATEDNESS=related SURVIVAL_KIN_THRESH=0 SURVIVAL_REMOVED_WARN_SHARE=x SURVIVAL_TIE_SEED=0 "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" RUN_LABEL=relatedness "$L" --dry-run 2>&1)"; rc2=$?
[[ $rc -eq 2 && $rc2 -eq 2 ]] && has "$out" "REFUSED: SURVIVAL_RELATEDNESS=related; use auto, unrelated, frailty or spagrm" && has "$out" "REFUSED: SURVIVAL_KIN_THRESH=0; use a number > 0" \
    && has "$out" "REFUSED: SURVIVAL_REMOVED_WARN_SHARE=x; use a number > 0" && has "$out" "REFUSED: SURVIVAL_TIE_SEED=0; use a whole number >= 1" && has "$o2" "RUN_LABEL=relatedness is the name of a results folder" \
    && ok "the four switches checked against their domains before anything is queued; RUN_LABEL=relatedness (the unrelated sets' folder) refused" || bad "domains: $rc/$rc2 $(grep REFUSED <<< "$out$o2")"
rm -rf "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" SKIP_PCAIR=true TRAITS_LIST=os "$L" --dry-run 2>&1)"; o2="$(cd /tmp && env "${SITE[@]}" SKIP_PCAIR=true TRAITS_LIST=os "$L" 2>&1)"; rc2=$?
[[ $rc2 -eq 2 ]] && has "$out" "WARNING: missing ${C}/results/pcair/cohort.pcrelate.kinship.rds (SKIP_PCAIR=true: step 1a" && has "$out" "WARNING: missing ${C}/results/pcair/cohort.pcrelate.grm.rds (SKIP_PCAIR=true: step 1a" \
    && has "$o2" "REFUSED: missing ${C}/results/pcair/cohort.pcrelate.kinship.rds" && [[ ! -e "${C}/results/run_record" ]] \
    && ok "SKIP_PCAIR=true without step 0's kinship (and, with auto, the GRM): the dry run warns, a launch refuses before queuing" || bad "skip pcair: rc=$rc2 $(grep -i 'missing' <<< "$out$o2" | head -3)"
# A survival task whose step 1a never filed its verdict, or filed a FAIL, stops at its gate
mkdir -p "${W}/gw11_qc/assertions.d"; printf 'pcair_pc_merge\tPASS\t8\tx\nduplicates_removed\tPASS\t0\tx\n' > "${W}/gw11_qc/assertions.d/s.tsv"; printf 'sample_id\n' > "${W}/gw11_ph.tsv"
out="$(cd "$C" && SLURM_ARRAY_TASK_ID=1 SURVIVAL_RELATEDNESS=unrelated GWAS_QC_DIR="${W}/gw11_qc" PHENO="${W}/gw11_ph.tsv" bash "$G" EUR os survival 2>&1)"; rc=$?
printf 'unrelated_set\tFAIL\t6\tunrelated.EUR.kept.txt read back: 1 pair(s) among the 7 above 0.0884\n' > "${W}/gw11_qc/assertions.d/u.tsv"
o2="$(cd "$C" && SLURM_ARRAY_TASK_ID=1 SURVIVAL_RELATEDNESS=unrelated GWAS_QC_DIR="${W}/gw11_qc" PHENO="${W}/gw11_ph.tsv" bash "$G" EUR os survival 2>&1)"; rc2=$?
[[ $rc -eq 3 && $rc2 -eq 3 ]] && has "$out" "QC GATE: missing assertion unrelated_set" && has "$o2" "QC GATE: assertion unrelated_set failed: unrelated.EUR.kept.txt read back: 1 pair(s)" \
    && ! has "$out$o2" "stub Rscript" && ok "a survival task stops at its gate (exit 3) before the adapter when step 1a's unrelated_set is missing or FAILed" || bad "gate: $rc/$rc2 $(tail -2 <<< "$out") $(tail -2 <<< "$o2")"
rm -rf "${C:?}/results" "${C:?}/logs"
# Step 1a end to end on the stub bundle (fake Slurm, real R): a trio in EUR (S001, S002 the parents of S003) and a sib
# pair split across AFR and AMR (S005, S006); STRATA_LIST=EUR,AFR,AMR, so the analyses are EUR, AFR, AMR and POOLED
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1 \
   && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"; then
    KIN="${C}/data/handoff/structure/cohort.pcrelate.kinship.rds"; cp "$KIN" "${W}/gw11_kin.keep"
    HF="${C}/data/handoff/qc/heterozygosity_flags.tsv"; cp "$HF" "${W}/gw11_het.keep"
    "${REAL_RSCRIPT}" -e 'f <- commandArgs(TRUE)[1]; m <- readRDS(f); r <- function(a, b) { m[a, b] <<- 0.25; m[b, a] <<- 0.25 }
        r("S001", "S003"); r("S002", "S003"); r("S005", "S006"); saveRDS(m, f)' "$KIN"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR,AFR,AMR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
    RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"; R1="${C}/results/relatedness"
    UL="$(cat "${C}"/logs/unrelated_set_*.out 2>/dev/null)"; UE="$(cat "${C}"/logs/unrelated_set_*.err 2>/dev/null)"
    kept() { grep -v '^#' "${R1}/unrelated.$1.kept.txt" 2>/dev/null | paste -sd, -; }
    [[ $rc -eq 0 && "$(kept EUR)" == "S001,S002" && "$(kept AFR)" == "S004,S005" && "$(kept AMR)" == "S006,S007" && "$(kept POOLED)" == "S001,S002,S004,S005,S007,S008" ]] \
        && grep -q '^# unrelated set of the analysis EUR: 2 of 3 candidates kept (kinship > 0.0884, seed 20261201' "${R1}/unrelated.EUR.kept.txt" \
        && ok "per analysis (RL-1): EUR loses the trio's child; AFR and AMR keep both sibs (each sib's relative is in the other stratum); POOLED (everyone) loses the child and one sib" \
        || bad "per-analysis sets: rc=$rc EUR=$(kept EUR) AFR=$(kept AFR) AMR=$(kept AMR) POOLED=$(kept POOLED) $(tail -5 <<< "$UL")"
    [[ "$(grep -v '^##' "${R1}/unrelated.removed.tsv" | cut -f1,3,4,5,6,7 | paste -sd'|' -)" == $'analysis\tiid\tstratum\tn_relatives\trelatives\tkinship|EUR\tS003\tEUR\t2\tS001,S002\t0.2500,0.2500|POOLED\tS003\tEUR\t2\tS001,S002\t0.2500,0.2500|POOLED\tS006\tAMR\t1\tS005\t0.2500' ]] \
        && grep -q 'tied at 1 relative(s) above 0.0884 still in the set with S005; equal call rate (1.0000): the seeded random pick (seed 20261201) removes the lowest draw (S006 0.6055, S005 0.7496)' "${R1}/unrelated.removed.tsv" \
        && grep -qx '## seed=20261201' "${R1}/unrelated.removed.tsv" && ! grep -q 'later ID' "${R1}/unrelated.removed.tsv" \
        && ok "the removed table: per analysis, each removed sample with its relatives, kinships and rule; the sib tie (equal call rates in the .bed) went to the seeded random pick (seed 20261201: S006 drew 0.6055, S005 0.7496), not to the ID; the seed in its '##' lines" \
        || bad "removed table: $(cat "${R1}/unrelated.removed.tsv" 2>&1 | tail -6)"
    [[ "$(grep -v '^##' "${R1}/unrelated.counts.tsv" | cut -f1-6 | paste -sd'|' -)" == $'analysis\tn_candidates\tn_removed\tn_kept\tshare_removed\tprimary|EUR\t3\t1\t2\t0.3333\tfrailty|AFR\t2\t0\t2\t0\tunrelated|AMR\t2\t0\t2\t0\tunrelated|POOLED\t8\t2\t6\t0.25\tfrailty' ]] \
        && grep -qx '## pairs_split_across_strata=1 (pairs above 0.0884 whose two members are in two different strata and both kept, each in its own stratum'"'"'s set: they enter the pooled file and MR-MEGA as independent); e.g. S005 (AFR)-S006 (AMR)' "${R1}/unrelated.counts.tsv" \
        && grep -qP '^unrelated_set\tEUR\tNA\tNA\t3\t2\t1\t' "${RD}/qc/sample_accounting.tsv" && grep -qP '^unrelated_set\tPOOLED\tNA\tNA\t8\t6\t2\t' "${RD}/qc/sample_accounting.tsv" \
        && grep -qP '^AFR\t2\t0\t2\t0\tunrelated\tunrelated.AFR.kept.txt\tSURVIVAL_RELATEDNESS=auto: 0 of 2 candidates \(0.00 %\) leave the unrelated set at kinship > 0.0884, at most SURVIVAL_REMOVED_WARN_SHARE 0.05' "${R1}/unrelated.counts.tsv" \
        && ok "the decision table (auto): EUR 1 of 3 (33 %) and POOLED 2 of 8 (25 %) above 5 % -> frailty; AFR, AMR 0 % -> unrelated, each with its reason; the sib pair split across AFR and AMR counted; the run record's accounting per analysis" \
        || bad "counts: $(cat "${R1}/unrelated.counts.tsv") $(grep unrelated "${RD}/qc/sample_accounting.tsv")"
    N1="EUR (1 of 3, 33.33 %), POOLED (2 of 8, 25.00 %): more than SURVIVAL_REMOVED_WARN_SHARE = 0.05 (5.00 %) of the candidates would leave the unrelated set, so the primary survival model there is the Cox frailty model (coxme) on everyone, with the GRM"
    has "$UL" "NOTE: ${N1}" && has "$UE" "NOTE: ${N1}" && has "$UL" "!!!!!!!!!!" && grep -qF "## frailty_primary=${N1}" "${RD}/relatedness.tsv" \
        && grep -qF -- "- **The primary survival model is the frailty model in ${N1}" "${RD}/summary.md" && ! grep -q '^## warning=' "${RD}/relatedness.tsv" \
        && grep -qP '^unrelated_set\tPASS\t12\t.*EUR 1 of 3 removed \(33.33 %\) -> frailty; AFR 0 of 2 removed \(0.00 %\) -> unrelated' "${RD}/qc/qc_assertions.tsv" \
        && ok "where auto chose the frailty model: a loud NOTE in step 1a's log (stdout and stderr), the run record (relatedness.tsv, the top of summary.md) and the verdict, which PASSes (every kept list read back holds no related pair)" || bad "frailty note: $(grep -i 'note' <<< "$UL") $(grep -i frailty "${RD}/summary.md")"
    S="$(sed -n '/^## Relatives in the survival and binary analyses$/,/^## Heterozygosity outliers/p' "${RD}/summary.md")"
    has "$S" "SURVIVAL_RELATEDNESS=auto: step 1a chooses an unrelated set within each analysis" && has "$S" "| EUR | 3 | 1 | 2 | 0.3333 | frailty | SURVIVAL_RELATEDNESS=auto: 1 of 3 candidates (33.33 %) would leave" \
        && has "$S" "| AFR | 2 | 0 | 2 | 0 | unrelated |" && has "$S" "(seed 20261201)" && has "$S" "related pairs split across strata: 1 (" \
        && ok "summary.md: 'Relatives in the survival and binary analyses', each analysis with its candidates, removed, share, primary model and why; the seed; the pairs split across strata" || bad "summary section: $S"
    GA="$(awk -F'\t' 'NR > 1 && $1 == "gwas" {print $10 " || " $11; exit}' "${RD}/trace.tsv")"
    has "$GA" "--survival_relatedness auto --relatedness_decision ${R1}/unrelated.counts.tsv --unrelated_keep ${R1}/unrelated." && has "$GA" "--kinship ${C}/results/pcair/cohort.pcrelate.grm.rds" \
        && has "$GA" "results/relatedness/unrelated.counts.tsv=$(md5sum "${R1}/unrelated.counts.tsv" | cut -d' ' -f1)" \
        && grep -q "QC GATE: passed (pcair_pc_merge,duplicates_removed,unrelated_set)" "${C}"/logs/gwas_os_EUR_*_1.out \
        && grep -q "Relatives: step 1a decided for EUR: frailty (SURVIVAL_RELATEDNESS=auto: 1 of 3" "${C}"/logs/gwas_os_EUR_*_1.out \
        && grep -qP '^SURVIVAL_RELATEDNESS\tauto\tsettings$' "${RD}/params.tsv" && grep -qP '^SURVIVAL_TIE_SEED\t20261201\tsettings$' "${RD}/params.tsv" \
        && ok "the survival GWAS tasks: both inputs and the decision table (its md5 in each trace row), a gate that required step 1a's verdict, the decision in the log; params.tsv names the mode and the seed" || bad "gwas rows: $GA"
    # deterministic, and blind to the outcome: the same files from a launch on a phenotype file with the EFS and OS columns permuted
    cp "${R1}/unrelated.POOLED.kept.txt" "${W}/gw11_kept.1"; cp "${R1}/unrelated.removed.tsv" "${W}/gw11_removed.1"; cp "${R1}/unrelated.counts.tsv" "${W}/gw11_counts.1"
    PH="${C}/data/handoff/phenotypes/phenotypes.tsv"
    awk -F'\t' 'BEGIN {OFS = "\t"} NR == 1 {print; next} {r[NR] = $0; v5[NR] = $5; v6[NR] = $6; v7[NR] = $7; v8[NR] = $8; n = NR}
        END {for (i = 2; i <= n; i++) {m = split(r[i], f, "\t"); j = n + 2 - i; f[5] = v5[j]; f[6] = v6[j]; f[7] = v7[j]; f[8] = v8[j]
             l = f[1]; for (k = 2; k <= m; k++) l = l OFS f[k]; print l}}' "$PH" > "${W}/gw11_permuted.tsv"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR,AFR,AMR TRAITS_LIST=os PHENO_IN="${W}/gw11_permuted.tsv" FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
    RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
    [[ $rc -eq 0 ]] && ! cmp -s "$PH" "${W}/gw11_permuted.tsv" && cmp -s "${W}/gw11_kept.1" "${R1}/unrelated.POOLED.kept.txt" && cmp -s "${W}/gw11_removed.1" "${R1}/unrelated.removed.tsv" \
        && cmp -s "${W}/gw11_counts.1" "${R1}/unrelated.counts.tsv" && ! grep -qi 'pheno' <<< "$(awk -F'\t' 'NR > 1 && $1 == "unrelated_set" {print $10}' "${RD}/trace.tsv")" \
        && ok "deterministic for a fixed seed, and blind to the outcome: a second launch, EFS and OS permuted in the phenotype file, gives byte-identical sets, removed and decision tables; without SAMPLE_SUBSET step 1a reads no phenotype file" || bad "determinism: rc=$rc $(diff "${W}/gw11_counts.1" "${R1}/unrelated.counts.tsv")"
    # the seed decides the tie, and is recorded
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os SURVIVAL_TIE_SEED=1 FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
    RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
    [[ $rc -eq 0 && "$(kept POOLED)" == "S001,S002,S004,S006,S007,S008" ]] && grep -qx '## seed=1' "${R1}/unrelated.removed.tsv" && grep -qx '## seed=1' "${RD}/relatedness.tsv" \
        && grep -q 'removes the lowest draw (S005 0.2017, S006 0.8984)' "${R1}/unrelated.removed.tsv" && grep -qP '^SURVIVAL_TIE_SEED\t1\tenvironment$' "${RD}/params.tsv" \
        && ok "SURVIVAL_TIE_SEED=1: the sib tie goes the other way (S005 drew 0.2017, S006 0.8984); the seed in the removed table, relatedness.tsv and params.tsv" || bad "seed 1: rc=$rc POOLED=$(kept POOLED)"
    # SURVIVAL_RELATEDNESS=unrelated: the same sets, unrelated everywhere, a WARNING where the share is above 5 %
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os ARM=survival_unrelated FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
    R2="${C}/results/survival_unrelated/relatedness"; RD="$(ls -d "${C}"/results/survival_unrelated/run_record/*/ | head -1)"; RD="${RD%/}"
    W1="relatives are not few in EUR (1 of 3, 33.33 %), POOLED (2 of 8, 25.00 %): more than SURVIVAL_REMOVED_WARN_SHARE = 0.05 (5.00 %) of the candidates removed at kinship > 0.0884"
    [[ $rc -eq 0 ]] && [[ "$(grep -v '^##' "${R2}/unrelated.counts.tsv" | cut -f1,6 | paste -sd'|' -)" == $'analysis\tprimary|EUR\tunrelated|POOLED\tunrelated' ]] \
        && grep -qF "## warning=${W1}" "${RD}/relatedness.tsv" && grep -qF -- "- **WARNING (relatives in the survival analyses): ${W1}" "${RD}/summary.md" \
        && ok "ARM=survival_unrelated (SURVIVAL_RELATEDNESS=unrelated): the same sets, Cox on the unrelated set in every analysis, and a WARNING naming the analyses above 5 %" || bad "unrelated arm: rc=$rc $(cat "${R2}/unrelated.counts.tsv" 2>&1 | tail -5)"
    # nobody is dropped for a relative who is not in the analysis: SAMPLE_SUBSET without the trio's child (study group SJ_TXV),
    # or the child a heterozygosity outlier (HET_OUTLIERS=exclude)
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR,AFR,AMR TRAITS_LIST=os SAMPLE_SUBSET=study_group=COG_P9900,COG_AALL0232_0331 RUN_LABEL=sub FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
    R3="${C}/results/sub/relatedness"
    [[ $rc -eq 0 ]] && [[ "$(grep -v '^##' "${R3}/unrelated.counts.tsv" | cut -f1-4 | paste -sd'|' -)" == $'analysis\tn_candidates\tn_removed\tn_kept|EUR\t2\t0\t2|AFR\t1\t0\t1|AMR\t1\t0\t1|POOLED\t4\t1\t3' ]] \
        && grep -qx '## sample_subset=study_group=COG_P9900,COG_AALL0232_0331' "${R3}/unrelated.counts.tsv" && grep -q 'read: sample_id and study_group of phenotypes.tsv only' "${R3}/unrelated.counts.tsv" \
        && ok "SAMPLE_SUBSET (RL-1): the trio's child is not in the subset, so EUR's parents both stay; POOLED's candidates are the subset's 4 (the sib pair loses one); step 1a read the ID and the subset column only" || bad "subset sets: rc=$rc $(cat "${R3}/unrelated.counts.tsv" 2>&1 | tail -5)"
    awk -F'\t' 'BEGIN {OFS = "\t"} $1 == "S003" {$9 = "outlier_high_F"} $1 == "S001" {$9 = "review"} {print}' "${W}/gw11_het.keep" > "$HF"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
    out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && [[ "$(grep -v '^##' "${R1}/unrelated.counts.tsv" | cut -f1-4,6 | paste -sd'|' -)" == $'analysis\tn_candidates\tn_removed\tn_kept\tprimary|EUR\t2\t0\t2\tunrelated|POOLED\t7\t1\t6\tfrailty' ]] \
        && grep -q '^## heterozygosity=outliers excluded (robust |z| > 4 within the GrafAnc group): 1 of 8 (1 outlier_high_F, 0 outlier_low_F); the review group (3 < |z| <= 4) kept: 1' "${R1}/unrelated.counts.tsv" \
        && ok "a heterozygosity outlier (S003, HET_OUTLIERS=exclude) is no candidate, so it costs its parents nothing: EUR keeps both (0 of 2, unrelated); the review sample (S001) stays" || bad "het sets: rc=$rc $(cat "${R1}/unrelated.counts.tsv" 2>&1 | tail -4)"
    cp "${W}/gw11_het.keep" "$HF"
    # the verdict alone: SURVIVAL_REMOVED_WARN_SHARE above the share removed; --check of a doctored or missing kept list; the GRM refused
    o1="$(cd "$C" && GWAS_QC_DIR="${W}/gw11_cli_qc" "${REAL_RSCRIPT}" bin/unrelated_set.R --kinship results/pcair/cohort.pcrelate.kinship.rds --mode auto --warn_share 0.5 --out_prefix "${W}/gw11_cli/u" 2>&1)"; r1=$?
    [[ $r1 -eq 0 ]] && ! has "$o1" "WARNING" && ! has "$o1" "NOTE" && ! grep -q '^## \(warning\|frailty_primary\)=' "${W}/gw11_cli/u.counts.tsv" && grep -qP '^POOLED\t8\t2\t6\t0.25\tunrelated\t' "${W}/gw11_cli/u.counts.tsv" \
        && ok "SURVIVAL_REMOVED_WARN_SHARE 0.5 with 25 % removed: auto keeps the unrelated set (POOLED, the default analysis), no note anywhere" || bad "no warning: rc=$r1 $o1"
    { cat "${R1}/unrelated.POOLED.kept.txt"; echo S003; } > "${W}/gw11_bad.txt"
    o1="$(cd "$C" && GWAS_QC_DIR="${W}/gw11_chk" "${REAL_RSCRIPT}" bin/unrelated_set.R --check "${W}/gw11_bad.txt" --kinship results/pcair/cohort.pcrelate.kinship.rds 2>&1)"; r1=$?
    o2="$(cd "$C" && GWAS_QC_DIR="${W}/gw11_chk" "${REAL_RSCRIPT}" bin/unrelated_set.R --check "${W}/gw11_none.txt" --kinship results/pcair/cohort.pcrelate.kinship.rds 2>&1)"; r2=$?
    o3="$(cd "$C" && GWAS_QC_DIR="${W}/gw11_chk" "${REAL_RSCRIPT}" bin/unrelated_set.R --check "${R1}/unrelated.POOLED.kept.txt" --kinship results/pcair/cohort.pcrelate.kinship.rds 2>&1)"; r3=$?
    o4="$(cd "$C" && GWAS_QC_DIR="${W}/gw11_chk" "${REAL_RSCRIPT}" bin/unrelated_set.R --kinship results/pcair/cohort.pcrelate.grm.rds --out_prefix "${W}/gw11_grm/u" 2>&1)"; r4=$?
    [[ $r1 -eq 1 && $r2 -eq 1 && $r3 -eq 0 && $r4 -eq 2 ]] \
        && has "$o1" "QC FAIL unrelated_set (n=7) gw11_bad.txt re-checked at kinship > 0.0884 (2nd degree or closer): 2 pair(s) among the 7 above 0.0884" \
        && has "$o2" "QC FAIL unrelated_set" && has "$o2" "gw11_none.txt is missing or empty" && has "$o3" "QC PASS unrelated_set (n=6)" \
        && has "$o4" "looks like the GRM (2 x kinship, diagonal ~1)" && has "$o4" "QC FAIL unrelated_set" \
        && ok "unrelated_set FAILs when a kept pair is above the threshold (S003 added back) or the kept list is missing (--check, exit 1), and refuses the GRM for the kinship (exit 2); PASS on step 1a's list" || bad "check: $r1/$r2/$r3/$r4 $o1 $o2 $o4"
    cp "${W}/gw11_kin.keep" "$KIN"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
else
    echo "  (real R with data.table and optparse, or real .rds files in the stub bundle, not available: step 1a end-to-end checks skipped)"
fi
# The adapter on toy Tractor files (survival; no GENESIS needed)
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/gw11"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 60 AFR,EUR >/dev/null
    # a kinship of the 120 toy samples: a trio (T0003 the child of T0001 and T0002), a sib pair (T0010, T0011), first cousins (T0020, T0021)
    "${REAL_RSCRIPT}" -e 'a <- commandArgs(TRUE); ids <- readLines(a[1]); k <- diag(0.5, length(ids)); dimnames(k) <- list(ids, ids)
        r <- function(x, y, v) { k[x, y] <<- v; k[y, x] <<- v }
        r("T0001", "T0003", 0.25); r("T0002", "T0003", 0.25); r("T0010", "T0011", 0.25); r("T0020", "T0021", 0.0625)
        saveRDS(k, a[2]); saveRDS(2 * k, a[3])
        for (j in 1:7) { x <- sprintf("T%04d", 30 + 2 * j); y <- sprintf("T%04d", 31 + 2 * j); r(x, y, 0.25) }
        saveRDS(k, a[4])' "${TD}/toy.samples.txt" "${TD}/kin.rds" "${TD}/grm.rds" "${TD}/kin9.rds"
    printf 'sample_id\tstratum\n' > "${TD}/strata.tsv"; awk '{print $1 "\tTOY"}' "${TD}/toy.samples.txt" >> "${TD}/strata.tsv"
    u1a() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/unrelated_set.R" --strata_file strata.tsv --analyses TOY,POOLED "$@" >/dev/null 2>&1); }
    u1a --kinship kin.rds --mode auto --out_prefix rel/unrelated
    u1a --kinship kin9.rds --mode auto --out_prefix rel9/unrelated
    u1a --kinship kin.rds --mode unrelated --out_prefix relu/unrelated
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --mac_min 3 "$@" 2>&1); }
    AU=(--survival_relatedness auto --relatedness_decision rel/unrelated.counts.tsv --unrelated_kinship kin.rds --unrelated_kin_thresh 0.0884 --kinship grm.rds)
    out="$(ad "${AU[@]}" --output_prefix u/chr22)"; rc=$?
    O="${TD}/u/chr22.tractor_genesis.genomic_order.tsv.gz"; H="$(zcat "$O" 2>/dev/null | grep '^##')"
    [[ $rc -eq 0 && "$(grep -vc '^#' "${TD}/rel/unrelated.TOY.kept.txt")" -eq 118 ]] && grep -qx '## n=118' <<< "$H" \
        && grep -qx '## relatedness=unrelated (SURVIVAL_RELATEDNESS=auto: 2 of 120 candidates (1.67 %) leave the unrelated set at kinship > 0.0884, at most SURVIVAL_REMOVED_WARN_SHARE 0.05 (5.00 %)): Cox (coxph) on this analysis'"'"'s unrelated set unrelated.TOY.kept.txt: of each pair with kinship > 0.0884 (2nd degree or closer) one sample was removed before any fit, among this analysis'"'"'s candidates, without the phenotypes (ties: the lower call rate, then the seeded random pick, seed 20261201); no GRM in the null' <<< "$H" \
        && grep -q '^## method=.*null: Cox proportional hazards (Breslow ties), no GRM$' <<< "$H" \
        && grep -q '^## p_joint=score test; below 1e-04 (two or more dose terms) replaced by the likelihood-ratio refit (coxph;' <<< "$H" \
        && grep -q '^## spa=retrospective SPA' <<< "$H" && ! grep -q 'ignores the GRM' <<< "$H" \
        && grep -qx $'relatedness\tunrelated' "${TD}/u/chr22.run_counts.tsv" && grep -qx $'relatedness_given\tauto' "${TD}/u/chr22.run_counts.tsv" && grep -qx $'relatedness_share\t0.0167' "${TD}/u/chr22.run_counts.tsv" \
        && grep -qP '^unrelated_set\tTOY\tos\t22\t120\t118\t2\t' "${TD}"/qc/accounting.d/*.tsv \
        && has "$out" "Relatives (unrelated.counts.tsv, analysis TOY): --survival_relatedness auto -> unrelated: SURVIVAL_RELATEDNESS=auto: 2 of 120" \
        && ok "adapter, auto at 1.67 % (at most 5 %): Cox on the analysis's set, 120 -> 118 (the trio's child and one sib; the cousins stay), no GRM, so the retrospective SPA and the joint refit apply; '## relatedness=' says which and why (the share); run counts, accounting row" \
        || bad "adapter auto unrelated: rc=$rc $(tail -3 <<< "$out") | $H"
    out="$(ad --survival_relatedness auto --relatedness_decision rel9/unrelated.counts.tsv --unrelated_kinship kin9.rds --kinship grm.rds --output_prefix a9/chr22)"; rc=$?
    if ! "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("coxme", quietly = TRUE))' >/dev/null 2>&1; then
        [[ $rc -ne 0 ]] && grep -qP '^TOY\t120\t9\t111\t0.075\tfrailty\t' "${TD}/rel9/unrelated.counts.tsv" \
            && has "$out" "--survival_relatedness auto -> frailty: SURVIVAL_RELATEDNESS=auto: 9 of 120 candidates (7.50 %) would leave the unrelated set at kinship > 0.0884, more than SURVIVAL_REMOVED_WARN_SHARE 0.05 (5.00 %)" \
            && has "$out" "QC FAIL adapter_relatedness" && has "$out" "needs the R package coxme, which is not installed in this env" && has "$out" "Nothing is fitted without the GRM instead" \
            && ! has "$out" "Loading phenotype data" && [[ ! -e "${TD}/a9/chr22.run_counts.tsv" ]] \
            && ok "adapter, auto at 7.5 % (above 5 %): the frailty model on the GRM, everyone; without coxme (not installed here) it stops before reading anything, naming coxme and the share; no fallback" || bad "adapter auto frailty: rc=$rc $(tail -3 <<< "$out")"
    else
        H="$(zcat "${TD}/a9/chr22.tractor_genesis.genomic_order.tsv.gz" 2>/dev/null | grep '^##')"
        [[ $rc -eq 0 ]] && grep -qx '## n=120' <<< "$H" && grep -q '^## relatedness=frailty (SURVIVAL_RELATEDNESS=auto: 9 of 120 candidates (7.50 %) would leave' <<< "$H" \
            && grep -q 'no joint-test refit, and the saddlepoint' <<< "$H" && has "$out" "NOTE (relatives): the Cox frailty model on the GRM, everyone" \
            && ok "adapter, auto at 7.5 % (above 5 %): coxme on the GRM, everyone (120), no refit, and the table and the log say what the frailty route lacks" || bad "adapter auto frailty: rc=$rc $H"
        # the exact refit on the frailty route (11 Dec 2026; it had never run against the real coxme): --refit_screen_p 1 refits
        # every tested variant with coxme on the same GRM; the screen's columns stay those of the default run; P_PH_* NA
        # (cox.zph is not defined for coxme); a coxme fit that warns is kept and counted (n_exact_warned)
        out="$(ad --survival_relatedness auto --relatedness_decision rel9/unrelated.counts.tsv --unrelated_kinship kin9.rds --kinship grm.rds --refit_screen_p 1 --output_prefix a9x/chr22)"; rc=$?
        chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1]); d <- fread(commandArgs(TRUE)[2])
                old <- names(d)[seq_len(match("SE_P_EUR", names(d)))]; same <- identical(as.list(a[, ..old]), as.list(d[, ..old]))
                two <- a$DF_JOINT == 2 & !is.na(a$DF_JOINT); sc <- grepl("^screened", a$REFIT_METHOD)
                cat(same, sum(two) > 0, all(sc[two]), all(grepl("tractor: coxme frailty on the GRM", a$REFIT_METHOD[two])),
                    all(!is.na(a$BETA_AFR_EXACT[two] + a$SE_AFR_EXACT[two] + a$P_JOINT_LRT_EXACT[two] + a$BETA_TOTAL_EXACT[two])),
                    all(is.na(c(a$P_PH_AFR, a$P_PH_EUR, a$P_PH_TOTAL, a$P_PH_GLOBAL))), !any(grepl("FAILED", a$REFIT_METHOD)),
                    !any(grepl("[\"\x27#]", a$REFIT_METHOD)), sum(sc), "\n")' \
                "${TD}/a9x/chr22.tractor_genesis.genomic_order.tsv.gz" "${TD}/a9/chr22.tractor_genesis.genomic_order.tsv.gz" 2>&1)"
        NX="$(awk '{print $9}' <<< "$chk")"
        [[ $rc -eq 0 && "$chk" == "TRUE TRUE TRUE TRUE TRUE TRUE TRUE TRUE ${NX} " ]] && grep -qx $'n_exact_refit\t'"${NX}" "${TD}/a9x/chr22.run_counts.tsv" \
            && grep -qx $'n_exact_failed\t0' "${TD}/a9x/chr22.run_counts.tsv" && grep -qP '^n_exact_warned\t\d+$' "${TD}/a9x/chr22.run_counts.tsv" \
            && grep -q '^## exact_refit=layered: .*coxme with the null.s frailty on the GRM' <<< "$(zcat "${TD}/a9x/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^##')" \
            && ok "frailty route, --refit_screen_p 1: every 2-df variant (${NX} screened) refitted with coxme on the GRM, *_EXACT and P_JOINT_LRT_EXACT filled, P_PH_* NA, no FAILED, the screen's columns identical to the default run's; n_exact_refit / n_exact_failed / n_exact_warned in run_counts.tsv" \
            || bad "frailty exact refit: rc=$rc $chk $(tail -3 <<< "$out")"
    fi
    # the decision must be this analysis's: another subset, another heterozygosity rule, no row: FAIL before any fit
    o1="$(ad "${AU[@]}" --sample_subset study_group=REDIAL --output_prefix m1/chr22)"; r1=$?
    o2="$(ad "${AU[@]}" --relatedness_analysis AFR --output_prefix m2/chr22)"; r2=$?
    o3="$(ad --survival_relatedness auto --relatedness_decision none.tsv --unrelated_kinship kin.rds --kinship grm.rds --output_prefix m3/chr22)"; r3=$?
    o4="$(ad --survival_relatedness auto --relatedness_decision rel/unrelated.counts.tsv --unrelated_kinship kin.rds --output_prefix m4/chr22)"; r4=$?
    [[ $r1 -ne 0 && $r2 -ne 0 && $r3 -ne 0 && $r4 -ne 0 ]] && has "$o1" "QC FAIL adapter_relatedness" && has "$o1" "was chosen for another analysis than this task's (SAMPLE_SUBSET none there, study_group=REDIAL here)" \
        && has "$o2" "has no row for the analysis AFR (it has: TOY, POOLED)" && has "$o3" "the relatedness decision none.tsv is missing (step 1a" \
        && has "$o4" "--survival_relatedness auto needs --kinship, the GRM" \
        && ok "auto refuses a decision chosen for another subset, a table without this analysis's row, a missing table, and a task without the GRM (both inputs are needed)" || bad "auto refusals: $r1/$r2/$r3/$r4 $(grep -h 'FAIL\|Error' <<< "$o1$o2$o3$o4" | head -4)"
    UA=(--survival_relatedness unrelated --relatedness_decision relu/unrelated.counts.tsv --unrelated_kinship kin.rds --unrelated_kin_thresh 0.0884)
    out="$(ad "${UA[@]}" --output_prefix uu/chr22)"; rc=$?
    [[ $rc -eq 0 ]] && grep -qx '## n=118' <<< "$(zcat "${TD}/uu/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^##')" \
        && grep -q '^## relatedness=unrelated (SURVIVAL_RELATEDNESS=unrelated (chosen, not decided by the share): 2 of 120 candidates (1.67 %) leave the unrelated set' <<< "$(zcat "${TD}/uu/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^##')" \
        && has "$out" "QC PASS adapter_relatedness (n=118) os / TOY / chr22: survival, unrelated set unrelated.TOY.kept.txt (kinship > 0.0884, 2nd degree or closer): 2 of 120 joined samples left out as relatives" \
        && ok "SURVIVAL_RELATEDNESS=unrelated (explicit): the analysis's set from the decision table (kept_file), the share in '## relatedness='" || bad "adapter unrelated: rc=$rc $(tail -3 <<< "$out")"
    awk -F'\t' 'BEGIN {OFS = "\t"} NR == 1 {print; next} {r[NR] = $0; t[NR] = $7; e[NR] = $8; n = NR}
        END {for (i = 2; i <= n; i++) {m = split(r[i], f, "\t"); f[7] = t[n + 2 - i]; f[8] = e[n + 2 - i]; l = f[1]; for (k = 2; k <= m; k++) l = l OFS f[k]; print l}}' "${TD}/toy.phenotypes.tsv" > "${TD}/perm.phenotypes.tsv"
    out="$(ad "${AU[@]}" --phenotype perm.phenotypes.tsv --output_prefix p/chr22)"; rc=$?
    [[ $rc -eq 0 ]] && ! cmp -s "${TD}/toy.phenotypes.tsv" "${TD}/perm.phenotypes.tsv" && grep -qx $'n_relatives_left_out\t2' "${TD}/p/chr22.run_counts.tsv" && grep -qx $'n_null\t118' "${TD}/p/chr22.run_counts.tsv" \
        && ok "... with os_time / os_event permuted: the same 118 analysed and the same 2 left out (the set does not depend on the outcome)" || bad "permuted: rc=$rc $(tail -2 <<< "$out")"
    out="$(ad --survival_relatedness unrelated --unrelated_keep rel/none.txt --unrelated_kinship kin.rds --output_prefix m/chr22)"; r1=$?
    { cat "${TD}/rel/unrelated.TOY.kept.txt"; echo T0011; echo T0010; } > "${TD}/bad.txt"
    o2="$(ad --survival_relatedness unrelated --unrelated_keep bad.txt --unrelated_kinship kin.rds --output_prefix b/chr22)"; r2=$?
    o3="$(ad --survival_relatedness unrelated --unrelated_keep rel/unrelated.TOY.kept.txt --unrelated_kinship grm.rds --output_prefix g/chr22)"; r3=$?
    [[ $r1 -ne 0 && $r2 -ne 0 && $r3 -ne 0 ]] && has "$out" "QC FAIL adapter_relatedness (n=120) os / TOY / chr22: survival, unrelated set: the unrelated set rel/none.txt is missing" \
        && has "$o2" "QC FAIL adapter_relatedness (n=119) os / TOY / chr22: survival, unrelated set: bad.txt, against kin.rds: 1 pair(s) among the 119 above 0.0884, e.g. T0010-T0011 (0.2500)" \
        && has "$o3" "looks like the GRM (2 x kinship, diagonal ~1)" && ! has "$out$o2$o3" "Fitting null model" && [[ ! -e "${TD}/b/chr22.tractor_genesis.tsv.gz" ]] \
        && ok "adapter_relatedness FAILs, and the task stops before any fit, when the unrelated set is missing, holds a related pair (T0010-T0011 both listed), or is checked against the GRM instead of the kinship" || bad "adapter fails: $r1/$r2/$r3 $(grep 'QC FAIL\|Error' <<< "$out$o2$o3")"
    o1="$(ad "${UA[@]}" --kinship grm.rds --output_prefix x/chr22)"; r1=$?
    o2="$(ad --survival_relatedness frailty --kinship grm.rds --allow_unrelated_cox --output_prefix x/chr22)"; r2=$?
    o3="$(ad --model binary --trait mrd "${UA[@]}" --output_prefix x/chr22)"; r3=$?
    o4="$(ad --survival_relatedness frailty --output_prefix x/chr22)"; r4=$?
    [[ $r1 -ne 0 && $r2 -ne 0 && $r3 -ne 0 && $r4 -ne 0 ]] && has "$o1" "--survival_relatedness unrelated fits no GRM: drop --kinship" \
        && has "$o2" "frailty never falls back to a Cox model without it" && has "$o3" "--survival_relatedness applies to --model survival only" \
        && has "$o4" "--survival_relatedness frailty needs --kinship" \
        && ok "refused up front: unrelated with a GRM, frailty with --allow_unrelated_cox or without a GRM, the option on a binary trait" || bad "refusals: $r1/$r2/$r3/$r4"
    if ! "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("coxme", quietly = TRUE))' >/dev/null 2>&1; then
        out="$(ad --survival_relatedness frailty --kinship grm.rds --output_prefix f/chr22)"; rc=$?
        [[ $rc -ne 0 ]] && has "$out" "needs the R package coxme, which is not installed in this env" && has "$out" "Nothing is fitted without the GRM instead" \
            && has "$out" "QC FAIL adapter_relatedness" && ! has "$out" "Loading phenotype data" && [[ ! -e "${TD}/f/chr22.run_counts.tsv" ]] \
            && ok "--survival_relatedness frailty without coxme (not installed here): stops before reading anything, saying why; FAIL filed; no fallback to a Cox model without the GRM" || bad "frailty no coxme: rc=$rc $(tail -2 <<< "$out")"
    fi
    out="$(ad --output_prefix l/chr22)"; rc=$?
    [[ $rc -eq 0 ]] && grep -qx '## relatedness=none: every sample as given, no GRM and no unrelated set (--survival_relatedness not given)' <<< "$(zcat "${TD}/l/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^##')" \
        && has "$out" "QC INFO adapter_relatedness (n=120) os / TOY / chr22: survival, --survival_relatedness not given: no GRM and no unrelated set: every sample as given" \
        && ok "without --survival_relatedness (a run by hand): as before, and the table says so ('## relatedness=none: ...'); INFO filed" || bad "legacy: rc=$rc"
    # Downstream: the pooled file carries '## relatedness=' (once when the strata agree, per stratum otherwise); the lead-SNP comparison names each model's
    for s in S1 S2; do zcat "$O" | sed "s/^TOY\t/${s}\t/" | gzip > "${TD}/${s}.sumstats.gz"; done
    (cd "$TD" && "${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir . --strata S1,S2 --method fixed --output P1.gz --threads 1 >/dev/null 2>&1)
    zcat "${TD}/l/chr22.tractor_genesis.genomic_order.tsv.gz" | sed "s/^TOY\t/S2\t/" | gzip > "${TD}/S2.sumstats.gz"
    (cd "$TD" && "${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir . --strata S1,S2 --method fixed --output P2.gz --threads 1 >/dev/null 2>&1)
    r1="$(zcat "${TD}/P1.gz" 2>/dev/null | grep '^## relatedness' | cut -d= -f1 | paste -sd' ' -)"; r2="$(zcat "${TD}/P2.gz" 2>/dev/null | grep '^## relatedness' | cut -d= -f1 | paste -sd' ' -)"
    [[ "$r1" == "## relatedness" && "$r2" == "## relatedness_S1 ## relatedness_S2" ]] && grep -q '^## relatedness=unrelated (SURVIVAL_RELATEDNESS=auto: 2 of 120' <<< "$(zcat "${TD}/P1.gz")" \
        && ok "meta_analyze_strata.R: the pooled file carries '## relatedness=' once when the strata agree, one per stratum when they differ" || bad "pooled relatedness: '$r1' / '$r2'"
    for x in u l uu; do zcat "${TD}/${x}/chr22.tractor_genesis.genomic_order.tsv.gz" > "${TD}/${x}.tsv"; done
    out="$("${C}/bin/lead_snp_comparison.sh" --all --primary "${TD}/u.tsv" --comparison "${TD}/l.tsv" --output "${TD}/cmp.tsv" 2>&1)"; rc=$?
    o2="$("${C}/bin/lead_snp_comparison.sh" --all --primary "${TD}/u.tsv" --comparison "${TD}/uu.tsv" --output "${TD}/cmp2.tsv" 2>&1)"; rc2=$?
    [[ $rc -eq 0 && $rc2 -eq 0 ]] && grep -q '^## primary_relatedness=unrelated (SURVIVAL_RELATEDNESS=auto' "${TD}/cmp.tsv" && grep -q '^## comparison_relatedness=none: every sample as given' "${TD}/cmp.tsv" \
        && has "$out" "WARNING: the two models handle relatives differently" && ! has "$o2" "handle relatives differently" \
        && ok "lead_snp_comparison.sh: '## primary_relatedness=' and '## comparison_relatedness=', and a warning when the models differ (unrelated vs none), not when only the reason's words do (auto vs explicit unrelated, both on the set)" || bad "comparison: rc=$rc/$rc2 $out $o2"
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: relatedness adapter checks skipped)"
fi

section "SURVIVAL_RELATEDNESS=spagrm (2 Dec 2026): Cox on everyone, P_TOTAL by SPAGRM (GRAB), the Tractor terms NA"
out="$(cd /tmp && DRY_RUN=1 SURVIVAL_RELATEDNESS=spagrm bash "$G" EUR os survival 2>&1)"; rc=$?
cmd="$(grep '^\[DRY-RUN\] Rscript' <<< "$out")"
o2="$(cd /tmp && DRY_RUN=1 SURVIVAL_RELATEDNESS=spagrm GENO=/elsewhere/geno bash "$G" EUR os survival 2>&1)"
[[ $rc -eq 0 ]] && has "$cmd" "--kinship ${C}/results/pcair/cohort.pcrelate.grm.rds --survival_relatedness spagrm --spagrm_plink ${C}/data/handoff/genotypes/cohort.hardcall.maf01 " \
    && ! has "$cmd" "--unrelated" && ! has "$cmd" "--relatedness_decision" && has "$out" "[DRY-RUN] QC gate: bin/qc_gate.sh --require pcair_pc_merge,duplicates_removed --dir" \
    && has "$out" "Relatives: SURVIVAL_RELATEDNESS=spagrm: Cox on every sample, no frailty; P_TOTAL by SPAGRM on the GRM's related pairs" \
    && has "$(grep '^\[DRY-RUN\] Rscript' <<< "$o2")" "--spagrm_plink /elsewhere/geno " \
    && ok "survival task with SURVIVAL_RELATEDNESS=spagrm: the GRM, --survival_relatedness spagrm and the bundle's hard calls for the pairwise IBD (GENO overrides), no unrelated set, no step 1a gate" || bad "spagrm task: rc=$rc $out"
out="$(cd /tmp && env "${SITE[@]}" ARM=survival_spagrm "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" SURVIVAL_RELATEDNESS=spagrm "$L" --dry-run 2>&1)"; rc2=$?
o3="$(cd /tmp && env "${SITE[@]}" SURVIVAL_RELATEDNESS=spagrm RUN_LABEL=spagrm_check GENO=/nonexistent/geno "$L" --dry-run 2>&1)"; rc3=$?
o4="$(cd /tmp && env "${SITE[@]}" SURVIVAL_RELATEDNESS=spagrm RUN_LABEL=spagrm_check GENO=/nonexistent/geno "$L" 2>&1)"; rc4=$?
[[ $rc -eq 0 && $rc2 -eq 2 && $rc3 -eq 0 && $rc4 -eq 2 ]] && ! has "$out" "WARNING" && has "$out" "results/survival_spagrm (RUN_LABEL=survival_spagrm)" \
    && grep -qP '^  SURVIVAL_RELATEDNESS\tspagrm\tarm:survival_spagrm$' <<< "$out" \
    && grep -qP '^  SURVIVAL_ANALYSIS\tCox \(coxph\) on everyone, relatives kept, no frailty, in every analysis; P_TOTAL by SPAGRM \(PMID 39915470, R package GRAB; SPA_CUTOFF=2\).*the Tractor terms \(P_<anc>, P_JOINT, P_HET\) not tested.*\tderived$' <<< "$out" \
    && has "$out" "STEP 1a: no unrelated set (SURVIVAL_RELATEDNESS=spagrm" && ! grep -q 'unrelated sets (survival traits): sbatch' <<< "$out" \
    && [[ "$(grep -c 'GWAS \(efs\|os\) (survival) / .*--dependency=afterok:dry1 ' <<< "$out")" -eq 8 ]] \
    && has "$o2" "REFUSED: SURVIVAL_RELATEDNESS=spagrm, but this study's primary analysis is auto" \
    && has "$o3" "WARNING: missing /nonexistent/geno.bed (SURVIVAL_RELATEDNESS=spagrm reads it in every survival GWAS task; a launch would refuse)" \
    && has "$o4" "REFUSED: missing /nonexistent/geno.bed (SURVIVAL_RELATEDNESS=spagrm reads it" && [[ ! -d "${C}/results/spagrm_check/run_record" ]] \
    && ok "ARM=survival_spagrm: SPAGRM in every analysis, no step 1a, params.tsv says so (results/survival_spagrm/); without a RUN_LABEL refused (not the study's primary); without the bundle's hard calls a dry run warns, a launch refuses" \
    || bad "spagrm arm: rc=$rc/$rc2/$rc3/$rc4 $(grep -h 'REFUSED\|WARNING\|STEP 1a\|SURVIVAL_' <<< "$out$o2$o3$o4" | head -6)"
grep -q "spagrm: meta.survival && survival_relatedness == 'spagrm'" "${C}/subworkflows/gwas/main.nf" && grep -q "if (!(survival_relatedness in \['frailty', 'spagrm'\]) || bin_sets)" "${C}/subworkflows/gwas/main.nf" \
    && grep -q 'rel_args = "--survival_relatedness spagrm --spagrm_plink relatedness/${rel_bed.baseName}"' "${C}/modules/local/tractor_genesis_adapter/main.nf" \
    && grep -q "params.survival_relatedness in \['auto', 'unrelated', 'frailty', 'spagrm'\]" "${C}/main.nf" && grep -q "survival_relatedness = spagrm takes SPAGRM's sparse GRM from the GRM" "${C}/main.nf" \
    && grep -q 'conda-forge::r-grab' "${C}/modules/local/tractor_genesis_adapter/main.nf" \
    && grep -q "surv_rel in \['frailty', 'spagrm'\]" "${C}/modules/local/gxg_interaction/main.nf" && grep -q "surv_rel in \['frailty', 'spagrm'\]" "${C}/modules/local/prs_admixed/main.nf" \
    && ok "Nextflow: survival_relatedness = spagrm accepted (with the GRM), no UNRELATED_SET for the survival traits, TRACTOR_GENESIS gets the group's PLINK hard calls for the IBD; GxG and PRS validation keep everyone" || bad "nextflow spagrm wiring"
# the readers: a stratum table whose '## P_JOINT=not tested' line (spagrm) says P_JOINT is no test: P_TOTAL is used
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("data.table", quietly = TRUE))' >/dev/null 2>&1 && python3 -c 'import pandas' >/dev/null 2>&1; then
    TD="${W}/spagrm_read"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); source(file.path(commandArgs(TRUE)[1], "bin", "sumstats_io.R"))
        d <- data.table(STRATUM = "EUR", CHR = 1L, POS = 1:20 * 1000L, ID = paste0("1:", 1:20 * 1000, ":A:G"), REF = "A", ALT = "G", N = 100L,
                        BETA_TOTAL = 0.1, SE_TOTAL = 0.05, P_TOTAL = c(1e-9, 1e-7, rep(0.5, 18)), P_JOINT = NA_real_, BETA_EUR = NA_real_, P_EUR = NA_real_, TESTABLE_TOTAL = 1L)
        fwrite_sumstats(d, file.path(commandArgs(TRUE)[2], "sg.sumstats.gz"), c(model = "survival", P_JOINT = "not tested (SURVIVAL_RELATEDNESS=spagrm: the Tractor terms are NA, ## tractor_terms=); P_TOTAL is this table'"'"'s test"))' "$C" "$TD"
    q1="$(cd "$TD" && "${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats sg.sumstats.gz --output-prefix q1 2>&1)"; r1=$?
    q2="$(cd "$TD" && "${REAL_RSCRIPT}" "${C}/bin/create_qq_plot.R" --sumstats sg.sumstats.gz --p-col P_JOINT --output-prefix q2 2>&1)"; r2=$?
    f1="$(cd "$TD" && python3 "${C}/bin/filter_gwas_results.py" --input sg.sumstats.gz --output f1.tsv --significant f1.sig.tsv --p-threshold 1e-5 2>&1)"; rf1=$?
    f2="$(cd "$TD" && python3 "${C}/bin/filter_gwas_results.py" --input sg.sumstats.gz --output f2.tsv --significant f2.sig.tsv --p-col P_JOINT 2>&1)"; rf2=$?
    [[ $r1 -eq 0 && $r2 -ne 0 && $rf1 -eq 0 && $rf2 -ne 0 ]] && has "$q1" "P column: P_TOTAL (P_JOINT in this file was not tested: SURVIVAL_RELATEDNESS=spagrm)" \
        && has "$q2" "--p-col P_JOINT: in this file P_JOINT was not tested" && has "$f1" "P column: P_TOTAL (P_JOINT in this file was not tested: SURVIVAL_RELATEDNESS=spagrm)" \
        && [[ "$(tail -n +2 "${TD}/f1.sig.tsv" | wc -l)" -eq 2 ]] && has "$f2" "--p-col P_JOINT: in this file P_JOINT was not tested" \
        && grep -q "untested <- any(grepl(\"^## \*P_JOINT=not tested\", hdr))" "${C}/bin/run_gxg_interaction.R" && grep -q 'sumstats_p_joint_not_tested(lw$meta' "${C}/bin/calculate_prs_admixed.R" \
        && grep -qF -- "== P_JOINT ]] && grep -q '^## *P_JOINT=not tested'" "${C}/slurm/submit_full_pipeline.sh" \
        && ok "a spagrm table ('## P_JOINT=not tested'): QQ plot and filter take P_TOTAL (2 hits, not the empty P_JOINT), an explicit P_JOINT is refused; GxG takes P_TOTAL, the LA-PRS refuses it, STEP 2 skips its P_JOINT QQ" \
        || bad "spagrm readers: $r1/$r2/$rf1/$rf2 $(tail -2 <<< "$q1$q2$f1$f2")"
else
    echo "  (pandas or real R with data.table not available: the spagrm reader checks skipped)"
fi
# the adapter on toy Tractor files: refusals up front; with GRAB, the run; without it, a stop before anything is read
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/spagrm"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 60 AFR,EUR >/dev/null
    # the GRM (2 x kinship) of the toy: a trio (T0003 the child of T0001 and T0002), a sib pair (T0010, T0011), first cousins (T0020, T0021);
    # their pairwise IBD (pa = P(IBD 2), pb, pc = P(IBD 0)); and PLINK hard calls of the 120 for GRAB::getPairwiseIBD
    "${REAL_RSCRIPT}" -e 'a <- commandArgs(TRUE); ids <- readLines(a[1]); k <- diag(0.5, length(ids)); dimnames(k) <- list(ids, ids)
        r <- function(x, y, v) { k[x, y] <<- v; k[y, x] <<- v }
        r("T0001", "T0003", 0.25); r("T0002", "T0003", 0.25); r("T0010", "T0011", 0.25); r("T0020", "T0021", 0.0625); saveRDS(2 * k, a[2])
        writeLines(c("ID1\tID2\tpa\tpb\tpc", "T0003\tT0001\t0\t1\t0", "T0003\tT0002\t0\t1\t0", "T0011\tT0010\t0.25\t0.5\t0.25", "T0021\tT0020\t0\t0.25\t0.75"), a[3])
        source(file.path(a[4], "bin", "spagrm.R")); set.seed(9); G <- matrix(rbinom(length(ids) * 3000, 2, 0.3), 3000)
        write_plink_bed(G, a[5], ids, paste0("m", 1:3000), chr = rep(1:22, length.out = 3000), pos = 1:3000)' \
        "${TD}/toy.samples.txt" "${TD}/grm.rds" "${TD}/ibd.tsv" "$C" "${TD}/geno"
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --mac_min 3 "$@" 2>&1); }
    o1="$(ad --survival_relatedness spagrm --spagrm_ibd ibd.tsv --output_prefix x/chr22)"; r1=$?
    o2="$(ad --survival_relatedness spagrm --kinship grm.rds --output_prefix x/chr22)"; r2=$?
    o3="$(ad --survival_relatedness spagrm --kinship grm.rds --spagrm_ibd ibd.tsv --unrelated_keep k.txt --output_prefix x/chr22)"; r3=$?
    o4="$(ad --survival_relatedness frailty --kinship grm.rds --spagrm_ibd ibd.tsv --output_prefix x/chr22)"; r4=$?
    o5="$(ad --model binary --trait mrd --survival_relatedness spagrm --kinship grm.rds --spagrm_ibd ibd.tsv --output_prefix x/chr22)"; r5=$?
    [[ $r1 -ne 0 && $r2 -ne 0 && $r3 -ne 0 && $r4 -ne 0 && $r5 -ne 0 ]] && has "$o1" "--survival_relatedness spagrm needs --kinship (the GRM" \
        && has "$o2" "needs --spagrm_plink (PLINK hard calls" && has "$o3" "--survival_relatedness spagrm is fitted on every sample, without step 1a" \
        && has "$o4" "--spagrm_plink / --spagrm_ibd need --survival_relatedness spagrm" && has "$o5" "--survival_relatedness applies to --model survival only" \
        && ok "spagrm refused up front: without the GRM, without the IBD source, with an unrelated set, the SPAGRM inputs with another model, on a binary trait" || bad "spagrm refusals: $r1/$r2/$r3/$r4/$r5"
    if "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("GRAB", quietly = TRUE))' >/dev/null 2>&1; then
        out="$(ad --survival_relatedness spagrm --kinship grm.rds --spagrm_ibd ibd.tsv --null_model_rds cache/n.rds --output_prefix s/chr22)"; rc=$?
        O="${TD}/s/chr22.tractor_genesis.genomic_order.tsv.gz"; H="$(zcat "$O" 2>/dev/null | grep '^##')"
        [[ $rc -eq 0 ]] && grep -qx '## n=120' <<< "$H" \
            && grep -q '^## relatedness=spagrm (SURVIVAL_RELATEDNESS=spagrm): Cox (coxph) on every sample, relatives kept, no frailty; P_TOTAL by SPAGRM (GRAB [0-9.]*) on the sparse GRM of grm.rds above 0.05 (4 related pair(s) among 7 samples in 3 families (size: 2 x2, 3 x1)) and the pairwise IBD probabilities (the table ibd.tsv)' <<< "$H" \
            && grep -q '^## tractor_terms=NA under SURVIVAL_RELATEDNESS=spagrm' <<< "$H" && grep -q '^## P_JOINT=not tested' <<< "$H" && grep -q '^## spa=SPAGRM (Xu et al. 2025, PMID 39915470' <<< "$H" \
            && grep -q '^## method=total-dose 1-df test by SPAGRM, relatives kept (the Tractor terms not tested' <<< "$H" \
            && [[ "$(zcat "$O" | grep -v '^##' | awk -F'\t' 'function na(v) { return v == "" || v == "NA" } NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
                                                          !na($c["P_TOTAL"]) && na($c["P_JOINT"]) && na($c["P_EUR"]) && na($c["BETA_AFR"])' | wc -l)" -eq 60 ]] \
            && has "$out" "QC PASS adapter_relatedness (n=120) os / TOY / chr22: survival, spagrm: Cox (coxph) on every sample (120), relatives kept, no frailty" \
            && grep -qx $'relatedness\tspagrm' "${TD}/s/chr22.run_counts.tsv" && grep -qx $'spagrm_pairs\t4' "${TD}/s/chr22.run_counts.tsv" && grep -qx $'n_spagrm_na\t0' "${TD}/s/chr22.run_counts.tsv" \
            && ok "adapter, spagrm: everyone (120), Cox without a frailty, P_TOTAL from SPAGRM on 60 variants, the Tractor terms NA; '## relatedness=', '## tractor_terms=', '## P_JOINT=not tested'; PASS filed; run counts" \
            || bad "adapter spagrm: rc=$rc $(tail -3 <<< "$out") | $H"
        o2="$(ad --survival_relatedness spagrm --kinship grm.rds --spagrm_plink geno --threads 4 --chunk_size 7 --output_prefix p/chr22)"; r2=$?
        o3="$(ad --survival_relatedness spagrm --kinship grm.rds --spagrm_ibd ibd.tsv --null_model_rds cache/n.rds --output_prefix s/chr21)"; r3=$?
        head -2 "${TD}/ibd.tsv" > "${TD}/ibd1.tsv"; o4="$(ad --survival_relatedness spagrm --kinship grm.rds --spagrm_ibd ibd1.tsv --output_prefix f/chr22)"; r4=$?
        cmpv="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(cmd = paste("zcat", commandArgs(TRUE)[1]), skip = "STRATUM"); b <- fread(cmd = paste("zcat", commandArgs(TRUE)[2]), skip = "STRATUM")
                cat(identical(a$ID, b$ID) && all(!is.na(b$P_TOTAL)) && max(abs(a$P_TOTAL - b$P_TOTAL)) < 1e-12, "\n")' "$O" "${TD}/p/chr22.tractor_genesis.genomic_order.tsv.gz" 2>&1)"
        [[ $r2 -eq 0 && $r3 -eq 0 && $r4 -ne 0 ]] && has "$o2" "pairwise IBD: GRAB::getPairwiseIBD on geno (3000 autosomal markers, MAF > 0.01 among the analysed samples)" && [[ "$cmpv" == "TRUE " ]] \
            && has "$o3" "null loaded from cache/n.rds" && has "$o4" "QC FAIL adapter_relatedness (n=120) os / TOY / chr22: survival, spagrm: 3 of the 4 related pair(s) (GRM > 0.05) have no pairwise IBD row in ibd1.tsv" \
            && ok "spagrm: the IBD by GRAB::getPairwiseIBD from PLINK hard calls, 4 forked workers, the same P_TOTAL; the null and SPAGRM's objects from the cache; a related pair without IBD: FAIL, stop" \
            || bad "spagrm plink / cache / missing IBD: $r2/$r3/$r4 cmp=$cmpv $(grep -h 'FAIL\|Error\|IBD' <<< "$o2$o4" | head -3)"
    else
        out="$(ad --survival_relatedness spagrm --kinship grm.rds --spagrm_ibd ibd.tsv --output_prefix g/chr22)"; rc=$?
        [[ $rc -ne 0 ]] && has "$out" "needs the R package GRAB, which is not installed in this env" && has "$out" "Nothing is tested without it instead" \
            && has "$out" "QC FAIL adapter_relatedness" && ! has "$out" "Loading phenotype data" && [[ ! -e "${TD}/g/chr22.run_counts.tsv" ]] \
            && ok "--survival_relatedness spagrm without GRAB (not installed here): stops before reading anything, saying why; FAIL filed; no fallback" || bad "spagrm no GRAB: rc=$rc $(tail -2 <<< "$out")"
    fi
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: the spagrm adapter checks skipped)"
fi

section "BINARY_RELATEDNESS (2 Dec 2026): the binary traits follow the survival rule (step 1a's sets; logistic on the set, else the GRM mixed model)"
out="$(SETTINGS_FILE=none bash -c 'source "$1/bin/run_record.sh"; rr_default BINARY_RELATEDNESS' _ "$C")"; o2="$(bash -c 'source "$1/bin/run_record.sh"; rr_default BINARY_RELATEDNESS' _ "$C")"
[[ "$out" == auto && "$o2" == auto ]] && grep -qx 'BINARY_RELATEDNESS = auto' "${C}/config/gwas_settings.txt" && grep -qx '# arm.binary_grm = BINARY_RELATEDNESS=grm TRAITS_LIST=mrd' "${C}/config/gwas_settings.txt" \
    && grep -qx '# arm.binary_unrelated = BINARY_RELATEDNESS=unrelated TRAITS_LIST=mrd' "${C}/config/gwas_settings.txt" \
    && ok "BINARY_RELATEDNESS: built-in auto and this study's auto; this study's ARM=binary_grm and ARM=binary_unrelated commented out since 11 Dec 2026 (D1: no binary trait), their lines kept" || bad "binary defaults: $out / $o2"
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR mrd binary 2>&1)"; rc=$?; cmd="$(grep '^\[DRY-RUN\] Rscript' <<< "$out")"
o2="$(cd /tmp && DRY_RUN=1 BINARY_RELATEDNESS=unrelated KINSHIP=/nonexistent/grm.rds bash "$G" AFR mrd binary 2>&1)"; c2="$(grep '^\[DRY-RUN\] Rscript' <<< "$o2")"
o3="$(cd /tmp && DRY_RUN=1 BINARY_RELATEDNESS=grm bash "$G" EUR mrd binary 2>&1)"; c3="$(grep '^\[DRY-RUN\] Rscript' <<< "$o3")"
[[ $rc -eq 0 ]] && has "$cmd" "--binary_relatedness auto --relatedness_decision ${C}/results/relatedness/unrelated.counts.tsv --unrelated_keep ${C}/results/relatedness/unrelated.EUR.kept.txt --unrelated_kinship ${C}/results/pcair/cohort.pcrelate.kinship.rds --unrelated_kin_thresh 0.0884 --kinship ${C}/results/pcair/cohort.pcrelate.grm.rds " \
    && has "$out" "[DRY-RUN] QC gate: bin/qc_gate.sh --require pcair_pc_merge,duplicates_removed,unrelated_set --dir" && ! has "$cmd" "--survival_relatedness" \
    && has "$c2" "--binary_relatedness unrelated --relatedness_decision ${C}/results/relatedness/unrelated.counts.tsv --unrelated_keep ${C}/results/relatedness/unrelated.AFR.kept.txt" && ! has "$c2" "--kinship " \
    && has "$c3" "--kinship ${C}/results/pcair/cohort.pcrelate.grm.rds --binary_relatedness grm " && ! has "$c3" "--relatedness_decision" && has "$o3" "[DRY-RUN] QC gate: bin/qc_gate.sh --require pcair_pc_merge,duplicates_removed --dir" \
    && has "$o3" "Relatives: BINARY_RELATEDNESS=grm: the GENESIS logistic mixed model with the GRM, every sample (P_JOINT the uncorrected score test)" \
    && ok "binary task: auto = both inputs and step 1a's decision (gate: unrelated_set); unrelated = the set, no GRM; grm = the GRM and --binary_relatedness grm, the structure gate only" || bad "binary tasks: rc=$rc $cmd | $c2 | $c3"
# the binary arms with a binary trait declared (SB: this study's settings with trait.mrd and the two arms, D1 above)
out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" ARM=binary_grm "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" ARM=binary_unrelated "$L" --dry-run 2>&1)"; rc2=$?
o3="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" BINARY_RELATEDNESS=grm "$L" --dry-run 2>&1)"; rc3=$?
o4="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" BINARY_RELATEDNESS=gmm "$L" --dry-run 2>&1)"; rc4=$?
[[ $rc -eq 0 && $rc2 -eq 0 && $rc3 -eq 2 && $rc4 -eq 2 ]] && has "$out" "Traits:    mrd" && has "$out" "results/binary_grm (RUN_LABEL=binary_grm)" \
    && grep -qP '^  BINARY_RELATEDNESS\tgrm\tarm:binary_grm$' <<< "$out" && grep -qP '^  BINARY_ANALYSIS\tthe GENESIS logistic mixed model with the GRM, everyone .*, in every analysis; no unrelated set\tderived$' <<< "$out" \
    && ! grep -q 'unrelated sets (survival / binary traits): sbatch' <<< "$out" && has "$out" "STEP 1a: the binary traits read no unrelated set (BINARY_RELATEDNESS=grm" \
    && [[ "$(grep -c 'GWAS mrd (binary) / .*--dependency=afterok:dry1 ' <<< "$out")" -eq 4 ]] \
    && has "$o2" "results/binary_unrelated (RUN_LABEL=binary_unrelated)" && grep -q "unrelated sets (survival / binary traits): sbatch .*submit_unrelated_set.sh none unrelated$" <<< "$o2" \
    && has "$o2" "STEP 1a: Submitting the unrelated set of each analysis for the binary traits (BINARY_RELATEDNESS=unrelated), kinship > 0.0884" \
    && [[ "$(grep -c 'GWAS mrd (binary) / .*--dependency=afterok:dry1:dry2 ' <<< "$o2")" -eq 4 ]] \
    && has "$o3" "REFUSED: BINARY_RELATEDNESS=grm, but this study's primary analysis is auto" && has "$o4" "REFUSED: BINARY_RELATEDNESS=gmm; use auto, unrelated or grm" \
    && ok "ARM=binary_grm (a binary trait declared: SB): the GRM mixed model everywhere, no step 1a, the binary arrays on step 0 only; ARM=binary_unrelated: step 1a with the binary decision only (modes none unrelated), the arrays wait on it; another value without a RUN_LABEL refused; an unknown value refused" \
    || bad "binary arms: rc=$rc/$rc2/$rc3/$rc4 $(grep -h 'REFUSED\|STEP 1a\|BINARY_' <<< "$out$o2$o3$o4" | head -6)"
grep -q "binary_relatedness         = 'auto'" "${C}/nextflow.config" && grep -q "params.binary_relatedness in \['auto', 'unrelated', 'grm'\]" "${C}/main.nf" \
    && grep -q "(binary_traits_on && params.binary_relatedness != 'grm')" "${C}/main.nf" && grep -q -- '--binary_mode ${bin_mode}' "${C}/modules/local/unrelated_set/main.nf" \
    && grep -q "(meta.binary && params.binary_relatedness != 'grm')" "${C}/subworkflows/gwas/main.nf" \
    && grep -q 'rel_args = "--binary_relatedness ${bin_rel} --relatedness_decision relatedness/${rel_counts.name}' "${C}/modules/local/tractor_genesis_adapter/main.nf" \
    && grep -q "meta.binary ? (bin_rel == 'grm' ? '--binary_relatedness grm'" "${C}/modules/local/gxg_interaction/main.nf" && grep -q "meta.binary ? (bin_rel == 'grm' ? '--binary_relatedness grm'" "${C}/modules/local/prs_admixed/main.nf" \
    && ok "Nextflow: binary_relatedness = 'auto' (auto | unrelated | grm), UNRELATED_SET writes the binary decision too (--binary_mode), TRACTOR_GENESIS, GxG and PRS validation of a binary trait read it" || bad "nextflow binary wiring"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1 \
   && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.kinship.rds"; then
    # step 1a with the binary decision: the stub bundle's kinship, a trio in EUR (S003 the child of S001, S002), a sib pair S005-S006
    TB="${W}/bin1a"; rm -rf "${TB:?}"; mkdir -p "$TB"; cp "${C}/data/handoff/structure/cohort.pcrelate.kinship.rds" "${TB}/kin.rds"
    "${REAL_RSCRIPT}" -e 'f <- commandArgs(TRUE)[1]; m <- readRDS(f); r <- function(a, b) { m[a, b] <<- 0.25; m[b, a] <<- 0.25 }; r("S001", "S003"); r("S002", "S003"); r("S005", "S006"); saveRDS(m, f)' "${TB}/kin.rds"
    o1="$(cd "$TB" && GWAS_QC_DIR="${TB}/qc" "${REAL_RSCRIPT}" "${C}/bin/unrelated_set.R" --kinship kin.rds --mode none --binary_mode auto --strata_file "${C}/data/handoff/ancestry/strata.tsv" --analyses EUR,AFR,POOLED --out_prefix b/unrelated 2>&1)"; r1=$?
    o2="$(cd "$TB" && GWAS_QC_DIR="${TB}/qc" "${REAL_RSCRIPT}" "${C}/bin/unrelated_set.R" --kinship kin.rds --mode none --binary_mode none --out_prefix n/unrelated 2>&1)"; r2=$?
    o3="$(cd "$TB" && GWAS_QC_DIR="${TB}/qc" "${REAL_RSCRIPT}" "${C}/bin/unrelated_set.R" --kinship kin.rds --mode auto --binary_mode unrelated --strata_file "${C}/data/handoff/ancestry/strata.tsv" --analyses EUR,POOLED --out_prefix u/unrelated 2>&1)"; r3=$?
    [[ $r1 -eq 0 && $r2 -eq 2 && $r3 -eq 0 ]] \
        && [[ "$(grep -v '^##' "${TB}/b/unrelated.counts.tsv" | cut -f1,3,6,9 | paste -sd'|' -)" == $'analysis\tn_removed\tprimary\tbinary_primary|EUR\t1\tnone\tgrm|AFR\t0\tnone\tunrelated|POOLED\t2\tnone\tgrm' ]] \
        && grep -qP '^EUR\t.*\tgrm\tBINARY_RELATEDNESS=auto: 1 of 3 candidates \(33.33 %\) would leave the unrelated set at kinship > 0.0884, more than SURVIVAL_REMOVED_WARN_SHARE 0.05 \(5.00 %\): the primary model is the GENESIS logistic mixed model with the GRM, everyone$' "${TB}/b/unrelated.counts.tsv" \
        && grep -q '^## grm_primary=EUR (1 of 3, 33.33 %), POOLED (2 of 8, 25.00 %): more than SURVIVAL_REMOVED_WARN_SHARE = 0.05 (5.00 %) of the candidates would leave the unrelated set, so the primary binary model there is the GENESIS logistic mixed model with the GRM on everyone: its P_JOINT is the score test, uncorrected' "${TB}/b/unrelated.counts.tsv" \
        && ! grep -q '^## frailty_primary=' "${TB}/b/unrelated.counts.tsv" && has "$o1" "QC PASS unrelated_set" && has "$o1" "SURVIVAL_RELATEDNESS=none, BINARY_RELATEDNESS=auto: EUR 1 of 3 removed (33.33 %) -> none, binary grm" \
        && has "$o2" "REFUSED: --mode none and --binary_mode none: no trait reads the set" \
        && [[ "$(grep -v '^##' "${TB}/u/unrelated.counts.tsv" | cut -f1,6,9 | paste -sd'|' -)" == $'analysis\tprimary\tbinary_primary|EUR\tfrailty\tunrelated|POOLED\tfrailty\tunrelated' ]] \
        && grep -q '^## binary_warning=relatives are not few in EUR (1 of 3, 33.33 %), POOLED (2 of 8, 25.00 %)' "${TB}/u/unrelated.counts.tsv" \
        && ok "step 1a, the binary decision (binary_primary, binary_reason) beside the survival one: auto -> grm where more than 5 % leave (EUR, POOLED), unrelated where none does (AFR); --mode none for no survival trait; a NOTE / WARNING in its '##' lines; nothing to decide refused" \
        || bad "binary step 1a: $r1/$r2/$r3 $(grep -v '^##' "${TB}/b/unrelated.counts.tsv" 2>&1 | cut -f1-9 | head -5) $(tail -2 <<< "$o2")"
else
    echo "  (real R with data.table and optparse, or real .rds files in the stub bundle, not available: the binary step 1a checks skipped)"
fi
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/binrel"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 60 AFR,EUR >/dev/null
    "${REAL_RSCRIPT}" -e 'a <- commandArgs(TRUE); ids <- readLines(a[1]); k <- diag(0.5, length(ids)); dimnames(k) <- list(ids, ids)
        r <- function(x, y, v) { k[x, y] <<- v; k[y, x] <<- v }
        r("T0001", "T0003", 0.25); r("T0002", "T0003", 0.25); r("T0010", "T0011", 0.25); saveRDS(k, a[2]); saveRDS(2 * k, a[3])
        for (j in 1:7) r(sprintf("T%04d", 30 + 2 * j), sprintf("T%04d", 31 + 2 * j), 0.25); saveRDS(k, a[4])' "${TD}/toy.samples.txt" "${TD}/kin.rds" "${TD}/grm.rds" "${TD}/kin9.rds"
    printf 'sample_id\tstratum\n' > "${TD}/strata.tsv"; awk '{print $1 "\tTOY"}' "${TD}/toy.samples.txt" >> "${TD}/strata.tsv"
    (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/unrelated_set.R" --strata_file strata.tsv --analyses TOY,POOLED --kinship kin.rds --mode none --binary_mode auto --out_prefix rel/unrelated >/dev/null 2>&1)
    (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/unrelated_set.R" --strata_file strata.tsv --analyses TOY,POOLED --kinship kin9.rds --mode auto --binary_mode auto --out_prefix rel9/unrelated >/dev/null 2>&1)
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait mrd --model binary --ancestries AFR,EUR --ref_ancestry EUR --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --mac_min 3 "$@" 2>&1); }
    BA=(--binary_relatedness auto --relatedness_decision rel/unrelated.counts.tsv --unrelated_kinship kin.rds --unrelated_kin_thresh 0.0884 --kinship grm.rds)
    o1="$(ad --binary_relatedness unrelated --relatedness_decision rel/unrelated.counts.tsv --unrelated_kinship kin.rds --kinship grm.rds --output_prefix x/chr22)"; r1=$?
    o2="$(ad --binary_relatedness auto --relatedness_decision rel/unrelated.counts.tsv --unrelated_kinship kin.rds --output_prefix x/chr22)"; r2=$?
    o3="$(ad --binary_relatedness grm --output_prefix x/chr22)"; r3=$?
    o4="$(ad --model survival --trait os --time_col os_time --event_col os_event "${BA[@]}" --output_prefix x/chr22)"; r4=$?
    [[ $r1 -ne 0 && $r2 -ne 0 && $r3 -ne 0 && $r4 -ne 0 ]] && has "$o1" "--binary_relatedness unrelated fits no GRM: drop --kinship" \
        && has "$o2" "--binary_relatedness auto needs --kinship, the GRM" && has "$o3" "--binary_relatedness grm needs --kinship" \
        && has "$o4" "--binary_relatedness applies to --model binary only" \
        && ok "binary refused up front: unrelated with a GRM, auto without the GRM, grm without it, the option on a survival trait" || bad "binary refusals: $r1/$r2/$r3/$r4"
    if "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("GENESIS", "GWASTools"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
        # the decision table is read after GENESIS is loaded (a binary null needs it), so this check needs GENESIS too
        o5="$(ad --binary_relatedness auto --relatedness_decision rel9/none.tsv --unrelated_kinship kin.rds --kinship grm.rds --output_prefix x/chr22)"; r5=$?
        [[ $r5 -ne 0 ]] && has "$o5" "QC FAIL adapter_relatedness" && has "$o5" "the relatedness decision rel9/none.tsv is missing" \
            && ok "binary auto with a missing decision table: adapter_relatedness FAIL, the task stops" || bad "binary missing decision: $r5 $(tail -2 <<< "$o5")"
        out="$(ad "${BA[@]}" --output_prefix u/chr22)"; rc=$?
        H="$(zcat "${TD}/u/chr22.tractor_genesis.genomic_order.tsv.gz" 2>/dev/null | grep '^##')"
        o9="$(ad --binary_relatedness auto --relatedness_decision rel9/unrelated.counts.tsv --unrelated_kinship kin9.rds --kinship grm.rds --output_prefix g/chr22)"; r9=$?
        H9="$(zcat "${TD}/g/chr22.tractor_genesis.genomic_order.tsv.gz" 2>/dev/null | grep '^##')"
        [[ $rc -eq 0 && $r9 -eq 0 ]] && grep -qx '## n=118' <<< "$H" \
            && grep -q '^## relatedness=unrelated (BINARY_RELATEDNESS=auto: 2 of 120 candidates (1.67 %) leave the unrelated set at kinship > 0.0884, at most SURVIVAL_REMOVED_WARN_SHARE 0.05 (5.00 %)): logistic regression (the GENESIS null without the GRM) on this analysis' <<< "$H" \
            && grep -q '^## p_joint=score test; below 1e-04 (two or more dose terms) replaced by the likelihood-ratio refit (glm;' <<< "$H" && grep -q '^## method=.*null: GENESIS logistic mixed model, no GRM$' <<< "$H" \
            && has "$out" "QC PASS adapter_relatedness (n=118) mrd / TOY / chr22: binary, unrelated set unrelated.TOY.kept.txt" \
            && grep -qx '## n=120' <<< "$H9" && grep -q '^## relatedness=grm (BINARY_RELATEDNESS=auto: 9 of 120 candidates (7.50 %) would leave the unrelated set' <<< "$H9" \
            && grep -q 'P_JOINT is the score test, uncorrected: there is no likelihood-ratio refit with a GRM' <<< "$H9" && grep -q '^## p_joint=score test (no likelihood-ratio refit: the null has a GRM)' <<< "$H9" \
            && has "$o9" "NOTE (relatives): the GENESIS logistic mixed model with the GRM, everyone" && has "$o9" "QC INFO adapter_relatedness (n=120) mrd / TOY / chr22: binary, grm:" \
            && grep -qx $'relatedness\tunrelated' "${TD}/u/chr22.run_counts.tsv" && grep -qx $'relatedness\tgrm' "${TD}/g/chr22.run_counts.tsv" \
            && ok "adapter, binary auto: at 1.67 % logistic regression on the set (118; fastSPA without the GRM, the joint refit), at 7.5 % the GENESIS mixed model with the GRM, everyone (120), its uncorrected joint test stated in the table, the verdict and the log" \
            || bad "adapter binary auto: rc=$rc/$r9 $(tail -3 <<< "$out$o9") | $H | $H9"
    else
        echo "  SKIP GENESIS / GWASTools not installed here: the binary routes are checked up to the null model (the refusals above)"
    fi
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: the binary relatedness adapter checks skipped)"
fi

section "QC-3 and SP-3 (1 Dec 2026): the heterozygosity outliers leave every analysis, the review group stays (ARM=het_keep_all keeps everyone); the adapter's lists keep testable hits only"
HF="${C}/data/handoff/qc/heterozygosity_flags.tsv"
out="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && grep -qP '^  HET_OUTLIERS\texclude\tsettings$' <<< "$out" \
    && grep -qF "  HET_FLAGS"$'\t'"outliers excluded: 8 samples flagged in ${HF}: 0 outlier_high_F, 0 outlier_low_F (robust |z| > 4), 0 review (3 < |z| <= 4), 8 none"$'\t'"derived" <<< "$out" \
    && has "$out" "Het. QC:   HET_OUTLIERS=exclude: the outliers leave every analysis, the review group stays; 8 samples flagged in ${HF}" \
    && ok "default (settings: HET_OUTLIERS = exclude): params.tsv's HET_OUTLIERS and HET_FLAGS (the bundle's count per flag), the launch log's 'Het. QC' line" || bad "het default: rc=$rc $(grep -i 'het' <<< "$out" | head -4)"
out="$(cd /tmp && env "${SITE[@]}" HET_OUTLIERS=keep "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" HET_OUTLIERS=keep RUN_LABEL=het_check "$L" --dry-run 2>&1)"; rc2=$?
o3="$(cd /tmp && env "${SITE[@]}" ARM=het_keep_all "$L" --dry-run 2>&1)"; rc3=$?
[[ $rc -eq 2 && $rc2 -eq 0 && $rc3 -eq 0 ]] \
    && has "$out" "REFUSED: HET_OUTLIERS=keep, but this study's primary analysis is HET_OUTLIERS=exclude (${C}/config/gwas_settings.txt): run it as an arm (ARM=het_keep_all writes results/het_keep_all/) or with a RUN_LABEL" \
    && has "$o2" "results/het_check (RUN_LABEL=het_check)" && grep -qP '^  HET_FLAGS\teveryone kept \(HET_OUTLIERS=keep\): 8 samples flagged in ' <<< "$o2" \
    && has "$o3" "results/het_keep_all (RUN_LABEL=het_keep_all)" && grep -qP '^  HET_OUTLIERS\tkeep\tarm:het_keep_all$' <<< "$o3" \
    && has "$o3" "Het. QC:   HET_OUTLIERS=keep: everyone kept (the sensitivity arm)" && grep -qx 'ARM_ALL = mrd_pos,mrd_neg' "${C}/config/gwas_settings.txt" \
    && ok "HET_OUTLIERS=keep without a RUN_LABEL: refused (it would overwrite the primary results); with one, or as ARM=het_keep_all (results/het_keep_all/, not in ARM_ALL): everyone kept, the flags still counted" \
    || bad "het keep: $rc/$rc2/$rc3 $(grep -i 'REFUSED\|het' <<< "$out$o2$o3" | head -6)"
mv "$HF" "${HF}.away"; rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" "$L" 2>&1)"; rc2=$?
o3="$(cd /tmp && env "${SITE[@]}" ARM=het_keep_all "$L" --dry-run 2>&1)"; rc3=$?
mv "${HF}.away" "$HF"
[[ $rc -eq 0 && $rc2 -eq 2 && $rc3 -eq 0 ]] && has "$out" "WARNING: missing ${HF} (HET_OUTLIERS=exclude reads it; a launch would refuse)" \
    && has "$o2" "REFUSED: missing ${HF}: HET_OUTLIERS=exclude (QC-3) leaves the bundle's heterozygosity outliers out of every analysis and reads them there" && [[ ! -e "${C}/results/run_record" ]] \
    && ! has "$o3" "WARNING: missing ${HF}" && grep -qF "  HET_FLAGS"$'\t'"everyone kept (HET_OUTLIERS=keep): no ${HF}"$'\t'"derived" <<< "$o3" \
    && ok "a bundle without qc/heterozygosity_flags.tsv: the dry run warns, a launch refuses before queuing anything (exclude reads it); ARM=het_keep_all runs without it and says so" \
    || bad "no het file: $rc/$rc2/$rc3 $(grep -i 'heterozyg\|REFUSED' <<< "$out$o2$o3" | head -5)"
g1="$(cd /tmp && DRY_RUN=1 bash "$G" EUR os survival 2>&1)"; g2="$(cd /tmp && DRY_RUN=1 bash "$G" EUR mrd binary 2>&1)"; g3="$(cd /tmp && DRY_RUN=1 HET_OUTLIERS=keep bash "$G" EUR mrd binary 2>&1)"
grep -q -- "--het_flags ${HF} --het_exclude outliers " <<< "$g1" && grep -q -- "--het_flags ${HF} --het_exclude outliers " <<< "$g2" && grep -q -- "--het_flags ${HF} --het_exclude none " <<< "$g3" \
    && ok "submit_gwas_array.sh: every trait gets the bundle's --het_flags with --het_exclude outliers; HET_OUTLIERS=keep: --het_exclude none, the flags still given so the tables count the outliers kept" \
    || bad "gwas het args: $(grep -o -- '--het[a-z_]* [^ ]*' <<< "$g1$g2$g3" | paste -sd' ' -)"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/het"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 30 AFR,EUR >/dev/null
    # T0001, T0002 outlier_high_F; T0003 outlier_low_F; T0004-T0006 review; the rest none (the contract's columns)
    awk 'BEGIN {print "IID\tgrafanc_group\tn_snps\tobserved_het\texpected_het\tF\tz\tz_reference\tflag"}
         {f = (NR <= 2) ? "outlier_high_F" : (NR == 3) ? "outlier_low_F" : (NR <= 6) ? "review" : "none"; print $1 "\tAFR\t100000\t0.3\t0.3\t0\t0\tgroup\t" f}' "${TD}/toy.samples.txt" > "${TD}/het.tsv"
    grep -v $'^T0010\t' "${TD}/het.tsv" > "${TD}/het_missing.tsv"
    # hd_qd / hd_ph: this block's QC directory and phenotype file (names no other section uses: PH and QD are taken)
    hd_qd="${TD}/qc"; hd_ph=toy.phenotypes.tsv
    hd() { (cd "$TD" && GWAS_QC_DIR="${hd_qd}" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype "${hd_ph}" \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --mac_min 3 "$@" 2>&1); }
    o1="$(hd_qd="${TD}/rr/qc"; hd --het_flags het.tsv --het_exclude outliers --output_prefix x/chr22)"; r1=$?
    o2="$(hd --het_flags het.tsv --het_exclude none --output_prefix k/chr22)"; r2=$?
    o3="$(hd --output_prefix n/chr22)"; r3=$?
    H1="$(zcat "${TD}/x/chr22.tractor_genesis.tsv.gz" 2>&1 | grep '^##')"; H2="$(zcat "${TD}/k/chr22.tractor_genesis.tsv.gz" 2>&1 | grep '^##')"; H3="$(zcat "${TD}/n/chr22.tractor_genesis.tsv.gz" 2>&1 | grep '^##')"
    [[ $r1 -eq 0 && $r2 -eq 0 && $r3 -eq 0 ]] && grep -qx '## n=117' <<< "$H1" && grep -qx '## n=120' <<< "$H2" \
        && grep -qxF '## heterozygosity=outliers excluded (robust |z| > 4 within the GrafAnc group): 3 of 120 (2 outlier_high_F, 1 outlier_low_F); the review group (3 < |z| <= 4) kept: 3; het.tsv' <<< "$H1" \
        && grep -qxF '## heterozygosity=everyone kept (HET_OUTLIERS=keep, the sensitivity arm): 3 outlier(s) (2 outlier_high_F, 1 outlier_low_F) and 3 in the review group among the 120 are in; het.tsv' <<< "$H2" \
        && grep -qxF '## heterozygosity=not applied: no --het_flags (HET_OUTLIERS=keep, or a run by hand)' <<< "$H3" \
        && grep -qx $'n_het_outliers_excluded\t3' "${TD}/x/chr22.run_counts.tsv" && grep -qx $'het_exclude\toutliers' "${TD}/x/chr22.run_counts.tsv" && grep -qx $'n_het_outliers_excluded\t0' "${TD}/k/chr22.run_counts.tsv" \
        && ok "adapter: --het_exclude outliers leaves T0001-T0003 out (n 120 -> 117; the 3 review samples stay), '## heterozygosity=' says so, run_counts counts them; none keeps all 120 and counts them; no flags: said so" \
        || bad "adapter het: $r1/$r2/$r3 $H1 | $(grep -i 'heterozyg\|error' <<< "$o1$o2$o3" | head -4)"
    o4="$(hd --het_flags het_missing.tsv --het_exclude outliers --output_prefix m/chr22)"; r4=$?
    o5="$(hd --het_flags het_missing.tsv --het_exclude none --output_prefix m2/chr22)"; r5=$?
    o6="$(hd --het_exclude outliers --output_prefix m3/chr22)"; r6=$?
    [[ $r4 -ne 0 && $r5 -eq 0 && $r6 -ne 0 ]] \
        && has "$o4" "heterozygosity flags: 1 analysed sample(s) have no row in het_missing.tsv, e.g. T0010 (one row per .fam IID is the contract): the outliers cannot be told apart" \
        && has "$o6" "--het_exclude outliers needs --het_flags" \
        && ok "adapter: an analysed sample without a row in the flags stops an exclude run, naming it (the outliers cannot be told apart); a keep run goes on; --het_exclude outliers without --het_flags: refused" \
        || bad "het missing row: $r4/$r5/$r6 $(tail -2 <<< "$o4") | $(tail -1 <<< "$o6")"
    # the run record: the accounting row and summary.md's section
    mkdir -p "${TD}/rr/trace.d"
    printf 'param\tvalue\tset_by\nHET_OUTLIERS\texclude\tsettings\nHET_FLAGS\toutliers excluded: 120 samples flagged in het.tsv: 2 outlier_high_F, 1 outlier_low_F (robust |z| > 4), 3 review (3 < |z| <= 4), 114 none\tderived\n' > "${TD}/rr/params.tsv"
    out="$(bash -c 'source "$1/bin/run_record.sh"; rr_finalize "$2"' _ "$C" "${TD}/rr" 2>&1)"; rc=$?
    S="$(sed -n '/^## Heterozygosity outliers (QC-3)$/,/^## Lead SNPs/p' "${TD}/rr/summary.md" 2>&1)"
    [[ $rc -eq 0 ]] && has "$S" "HET_OUTLIERS=exclude: outliers excluded: 120 samples flagged in het.tsv: 2 outlier_high_F, 1 outlier_low_F (robust |z| > 4), 3 review (3 < |z| <= 4), 114 none." \
        && has "$S" "| het_outliers | TOY | os | 120 | 117 | 3 | outliers excluded (robust |z| > 4 within the GrafAnc group): 3 of 120" \
        && grep -q $'^het_outliers\tTOY\tos\t22\t120\t117\t3\t' "${TD}/rr/qc/sample_accounting.tsv" \
        && ok "run record: the accounting row het_outliers (120 -> 117) in qc/sample_accounting.tsv; summary.md's 'Heterozygosity outliers (QC-3)': HET_OUTLIERS, the bundle's counts, a row per analysis" \
        || bad "het summary: rc=$rc $(tail -2 <<< "$out") | $S"
    # SP-3: a strong signal at variant 10 (22:110000), every event observed: the significant list keeps a hit only through a
    # testable test; with every test untestable (VALID_MAC_MIN 100000) the hits leave it, counted; top_hits keeps them, flagged
    cp "${TD}/toy.phenotypes.tsv" "${TD}/sig.phenotypes.tsv"
    "${REAL_RSCRIPT}" -e 'a <- commandArgs(TRUE); ph <- read.delim(a[1]); d <- 0
        for (f in a[-1]) { x <- read.delim(gzfile(f), check.names = FALSE); d <- d + unlist(x[10, ph$IID]) }
        set.seed(3); ph$os_time <- round(rexp(nrow(ph), 0.05 * exp(1.5 * d)), 2); ph$os_event <- 1L
        write.table(ph, a[1], sep = "\t", quote = FALSE, row.names = FALSE)' "${TD}/sig.phenotypes.tsv" "${TD}/toy.dosage.AFR.txt.gz" "${TD}/toy.dosage.EUR.txt.gz"
    o7="$(hd_ph=sig.phenotypes.tsv; hd --output_prefix s/chr22)"; r7=$?
    o8="$(hd_ph=sig.phenotypes.tsv; hd --valid_mac_min 100000 --output_prefix u/chr22)"; r8=$?
    SG="${TD}/s/chr22.tractor_genesis.significant.tsv"
    NU="$(awk -F'\t' '$1 == "n_significant_untestable" {print $2}' "${TD}/u/chr22.run_counts.tsv" 2>/dev/null)"
    [[ $r7 -eq 0 && $r8 -eq 0 ]] && grep -q $'\t22:110000:A:G\t' "$SG" \
        && grep -qxF '## validity_floor_filter=survival trait: a variant is listed only through a test whose TESTABLE flag is 1 (P_TOTAL: TESTABLE_TOTAL, P_<anc>: TESTABLE_<anc>, P_JOINT: TESTABLE_JOINT); 0 variant(s) with P < 1e-5 left out as untestable' "$SG" \
        && grep -qx $'n_significant_untestable\t0' "${TD}/s/chr22.run_counts.tsv" \
        && [[ ! -e "${TD}/u/chr22.tractor_genesis.significant.tsv" && "${NU:-0}" -ge 1 ]] && grep -qx $'n_testable_total\t0' "${TD}/u/chr22.run_counts.tsv" \
        && has "$o8" "Validity floor: ${NU} variant(s) with P < 1e-5 only through an untestable test left out of the significant list" \
        && grep -q $'\t22:110000:A:G\t' "${TD}/u/chr22.tractor_genesis.top_hits.tsv" \
        && ok "SP-3 adapter: the significant list keeps 22:110000 through a testable test ('## validity_floor_filter=', n_significant_untestable 0); every test untestable: its ${NU} hit(s) leave it, counted and logged; top_hits keeps them, flagged" \
        || bad "adapter floor: $r7/$r8 NU=$NU $(grep -i 'validity\|significant' <<< "$o7$o8" | head -4)"
fi

section "The bundle checker's QC tables of 1-2 Dec 2026 (sections 7, 7b, 7c, 8, ported from the harmonization copy): checked when there, an older bundle accepted"
MK="${C}/scripts/test/make_stub_bundle.sh"; CK="${C}/bin/check_handoff_bundle.sh"
# remanifest_qc B: B's manifest rebuilt after a deliberate edit (its '#' lines kept; reports/ with the role report)
remanifest_qc() { ( cd "$1" && { grep '^#' manifest.tsv; printf 'path\tsha256\tbytes\trole\n'
    d=(); for x in genotypes ancestry structure local_ancestry phenotypes qc run_record reports; do [[ -d "$x" ]] && d+=("$x"); done
    find "${d[@]}" -type f | LC_ALL=C sort | while read -r p; do r=other
        case "$p" in genotypes/cohort.hardcall.maf01.*) r=hardcall_maf01;; genotypes/cohort.hardcall.nomaf.*) r=hardcall_nomaf;; reports/*) r=report;; esac
        printf '%s\t%s\t%s\t%s\n' "$p" "$(sha256sum "$p" | cut -d' ' -f1)" "$(stat -c %s "$p")" "$r"; done; } > manifest.new && mv manifest.new manifest.tsv ); }
ck() { "$CK" "$1" --no-sha --allow-missing-tools 2>&1; }
QB="${W}/qcb"; rm -rf "${W:?}"/qcb*
STUB_QC_TABLES=1 STUB_REPORTS=1 bash "$MK" "$QB" >/dev/null 2>&1
STUB_QC_TABLES=1 STUB_SEX_CHECK=off STUB_PLATFORM_FREQ=off bash "$MK" "${QB}_off" >/dev/null 2>&1
o1="$(ck "${C}/data/handoff")"; r1=$?; o2="$(ck "$QB")"; r2=$?; o3="$(ck "${QB}_off")"; r3=$?
[[ $r1 -eq 0 && $r2 -eq 0 && $r3 -eq 0 ]] \
    && has "$o1" "QC flags: none (no qc/flags_samples.tsv, qc/flags_variants.tsv or qc/qc_summary.tsv: a bundle made before 1 Dec 2026); reports: none (manifest '# reports' absent: made before 2 Dec 2026)" \
    && has "$o2" "QC flags: 3 sample row(s), 5 variant row(s), sex check: 2 PROBLEM of 6 compared, platform frequency: 1 flagged of 6 tested in 1 comparison(s) (flag); reports: 5 step(s) accounted (1 not run), 1 sample(s) removed and 2 flagged in dropped_samples.tsv" \
    && has "$o3" "QC flags: 1 sample row(s), 4 variant row(s), sex check off, platform frequency off; reports: none" \
    && ok "checker: a bundle made before 1 Dec 2026 (no QC tables, no reports/) accepted as before, and said so; one with the flag tables, the sex check, the platform frequency check and reports/ checked and accepted; both checks off: accepted, said so" \
    || bad "checker, the QC tables: $r1/$r2/$r3 $(tail -1 <<< "$o1") | $(tail -1 <<< "$o2") | $(tail -1 <<< "$o3")"
check "checker: sections 7, 7b, 7c and 8 name the harmonization commits they were ported from" \
    bash -c "grep -q 'harmonization ec81eec' '$CK' && grep -q 'harmonization 92f0011' '$CK' && grep -q 'harmonization d06658c' '$CK' && grep -q 'harmonization 2e250b4' '$CK' && grep -q 'b1eb603' '$CK'"
qc_refuse() {   # NAME SOURCE CMD WANT: a copy of SOURCE broken by CMD (run inside it), the manifest rebuilt: refused with WANT
    local b="${W}/qcb_$1" out rc; rm -rf "$b"; cp -r "$2" "$b"; (cd "$b" && eval "$3"); remanifest_qc "$b"
    out="$(ck "$b")"; rc=$?
    if [[ $rc -ne 0 ]] && has "$out" "$4"; then ok "checker refuses $1: '$4'"; else bad "checker $1: rc=$rc $(tail -1 <<< "$out")"; fi; }
qc_refuse sex_problem_not_flagged "$QB" "sed -i 's/\tNA\tPROBLEM\$/\tNA\tOK/' qc/sex_check.tsv" "the sex_check rows of flags_samples.tsv are not the PROBLEM samples of sex_check.tsv"
qc_refuse sex_rows_out_of_order "$QB" "awk 'NR == 2 {a = \$0; next} NR == 3 {print; print a; next} {print}' qc/sex_check.tsv > t && mv t qc/sex_check.tsv" "sex_check.tsv rows are not the .fam IIDs in .fam order"
qc_refuse sex_status_unknown "$QB" "sed -i 's/\tTOO_FEW_X_SNPS\$/\tMAYBE/' qc/sex_check.tsv" "sex_check.tsv row of S007 (MAYBE): 9 tab-separated fields and a status OK, PROBLEM, NO_REPORTED_SEX or TOO_FEW_X_SNPS"
qc_refuse sex_table_missing "$QB" "rm qc/sex_check.tsv" "qc_summary.tsv says the sex check ran (sex_check flag) but qc/sex_check.tsv is missing or empty"
qc_refuse sex_table_but_check_off "${QB}_off" "cp '${QB}/qc/sex_check.tsv' qc/" "qc_summary.tsv says the sex check is off, but qc/sex_check.tsv is in the bundle"
qc_refuse one_table_of_three "$QB" "rm qc/flags_variants.tsv" "qc/flags_variants.tsv is missing, but the bundle carries the other QC tables of 1 Dec 2026"
qc_refuse old_bundle_with_sex_table "${C}/data/handoff" "cp '${QB}/qc/sex_check.tsv' qc/" "qc/sex_check.tsv is in the bundle without qc/qc_summary.tsv"
qc_refuse removed_sample_in_fam "$QB" "sed -i 's/^S999\t/S001\t/' qc/flags_samples.tsv" "flags_samples.tsv lists S001 (sample_call_rate) as removed upstream, but it is in the .fam"
qc_refuse summary_count_off "$QB" "sed -i 's/^\(6\t09_hwe\thwe\tvariants\tHWE p < 1e-06\tflag\t6\t\)1\t/\12\t/' qc/qc_summary.tsv" "qc_summary.tsv says check hwe (flag) flagged 2 and removed 0, but qc/flags_variants.tsv lists 1, 0 with action remove"
qc_refuse platform_status_unknown "$QB" "sed -i 's/\tnot tested (one chip in the group)\t/\tskipped\t/' qc/platform_frequency.tsv" "platform_frequency.tsv row of major AFR chipB (skipped)"
qc_refuse reports_undeclared "$QB" "sed -i '/^# reports\t/d' manifest.tsv" "reports/ is in the bundle but the manifest does not declare it ('# reports yes')"
qc_refuse report_not_indexed "$QB" "printf 'x\n' > reports/notes.txt" "reports/notes.txt is in reports/ but not in reports/index.tsv"
qc_refuse report_removals_off "$QB" "sed -i '/^S999\t/d' reports/dropped_samples.tsv" "reports/dropped_samples.tsv names 0 removed sample(s), but qc/sample_accounting.tsv removes 1"
qc_refuse reports_without_qc_tables "${C}/data/handoff" "{ head -1 manifest.tsv; printf '# reports\tyes\n'; tail -n +2 manifest.tsv; } > m && mv m manifest.tsv; cp -r '${QB}/reports' reports" \
    "the manifest declares reports/ ('# reports yes') but the bundle has no QC tables"

section "Step 0 (2 Dec 2026): the sex review, the QC flags in the launch log, EXCLUDE_SAMPLES in every step (the bundles of the section above)"
# The launch: step 0's bundle intake (a dry run writes nothing; a launch writes the review and its copy)
SR="${C}/results/qc/sex_review.tsv"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "QC flags:  samples 2 flagged and kept (sex_check 2), 1 removed upstream (sample_call_rate 1); variants 3 flagged and kept (hwe 1, platform_frequency 1, differential_missingness 1), 2 removed upstream (variant_call_rate 2)" \
    && has "$out" "Sex check: 4 sample(s) to review in results/qc/sex_review.tsv: 2 flagged by the harmonization sex check (PROBLEM), 3 whose genotype sex is not the phenotype file's sex (1 of them ambiguous), 1 both; qc/sex_check.tsv: 8 samples, OK 4, PROBLEM 2, NO_REPORTED_SEX 1, TOO_FEW_X_SNPS 1 (no genotype sex: not compared); sex compared for 7 (4 agree), unknown for 0; nobody is removed" \
    && has "$out" "Excluded:  EXCLUDE_SAMPLES: none (EXCLUDE_SAMPLES not set)" && has "$out" "Sex review: ${SR} (dry run: not written): 4 sample(s) to review" \
    && grep -qP '^  QC_FLAGS\tsamples 2 flagged and kept \(sex_check 2\), 1 removed upstream .*\tderived$' <<< "$out" && grep -qP '^  SEX_REVIEW\t4 sample\(s\) to review .*\tderived$' <<< "$out" \
    && grep -qP '^  EXCLUDED_SAMPLES\tnone \(EXCLUDE_SAMPLES not set\)\tderived$' <<< "$out" && grep -qP '^  SEX_COL\tsex\tdefault$' <<< "$out" && grep -qP '^  SEX_CODES\tmale:1,female:2\tdefault$' <<< "$out" \
    && [[ ! -e "$SR" ]] \
    && ok "step 0 (dry run): the QC flags per check and action, the sex review's counts (PROBLEM 2, the phenotype file 3 of them 1 ambiguous, 1 both, TOO_FEW_X_SNPS not compared), no exclusion: in the log and params.tsv (QC_FLAGS, SEX_REVIEW, EXCLUDED_SAMPLES); nothing written" \
    || bad "step 0 dry run: rc=$rc $(grep -E 'QC flags|Sex check|Excluded|REFUSED|WARNING' <<< "$out" | head -5)"
out="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" "$L" 2>&1)"; rc=$?
RX="$(ls -d "${C}"/results/run_record/*/ 2>/dev/null | head -1)"; RX="${RX%/}"
rows="$(awk -F'\t' '/^##/ {next} !h {h = 1; next} {print $1 ":" $2 ":" $3 ":" $4 ":" $10 ":" $11}' "$SR" 2>/dev/null | paste -sd' ' -)"
[[ $rc -eq 0 && "$rows" == "S002:chipA:male:female:PROBLEM:both S005:chipB:male:male:PROBLEM:sex_check S006:chipB:male:female:OK:phenotype S008:chipB:ambiguous:female:NO_REPORTED_SEX:phenotype" ]] \
    && [[ "$(awk '!/^##/ {print; exit}' "$SR")" == $'sample_id\tplatform\tgenotype_sex\tphenotype_sex\treported_sex\treported_sex_source\tF\tx_snps\ty_calls\tsex_check_status\tflagged_by\treason' ]] \
    && grep -q $'^S005\t.*; the phenotype file says male (sex = 1), as the genotypes do$' "$SR" \
    && grep -q $'^S006\t.*\tthe genotypes say male (chromosome X F 0.95), but the phenotype file says female (sex = 2); the harmonization sex check did not flag it (OK: the reported sex is male, from the input .fam)$' "$SR" \
    && grep -q $'^S008\t.*\tthe genotypes do not clearly say male or female (chromosome X F 0.51, ambiguous), but the phenotype file says female (sex = 2)' "$SR" \
    && grep -q $'^S002\tchipA\tmale\tfemale\tfemale\treported_sex_file\t0.97\t405\t28\tPROBLEM\tboth\tflagged by the harmonization sex check' "$SR" \
    && ! grep -q $'^S00[1347]\t' "$SR" && grep -q '^## counts=4 sample(s) to review' "$SR" && cmp -s "$SR" "${RX}/sex_review.tsv" \
    && grep -qP '^SEX_REVIEW\t4 sample\(s\) to review in results/qc/sex_review.tsv: ' "${RX}/params.tsv" \
    && ok "step 0 (launch): results/qc/sex_review.tsv lists S002 (both), S005 (the harmonization check; the phenotype file agrees with the genotypes), S006 (the phenotype file only), S008 (ambiguous against the phenotype file), each with the chip, both sexes, F, x_snps, y_calls and a reason in words; not S007 (TOO_FEW_X_SNPS) nor the agreeing ones; a copy in the run record" \
    || bad "sex review file: rc=$rc rows='$rows' $(tail -3 <<< "$out")"
o1="$(cd /tmp && env "${SITE[@]}" "$L" 2>&1)"; r1=$?
o2="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="${QB}_off" "$L" --dry-run 2>&1)"; r2=$?
[[ $r1 -eq 0 && $r2 -eq 0 ]] && has "$o1" "QC flags:  none in the bundle (no qc/flags_samples.tsv and qc/flags_variants.tsv: a bundle made before 1 Dec 2026)" \
    && has "$o1" "Sex check: no qc/sex_check.tsv in the bundle (a bundle made before 1 Dec 2026): nothing to review" \
    && [[ "$(grep -vc '^##' "$SR")" -eq 1 ]] && grep -q '^## sex_check=none: no qc/sex_check.tsv in the bundle' "$SR" \
    && has "$o2" "Sex check: not checked: the harmonization run did not check sex (qc/qc_summary.tsv: sex_check off, check_sex = false); nothing to review" \
    && has "$o2" "QC flags:  samples 0 flagged and kept, 1 removed upstream (sample_call_rate 1)" \
    && ok "an old bundle: no flag tables and no sex check, said so; the review is rewritten header-only (no review of another bundle left behind); check_sex = false upstream: 'not checked', said so" \
    || bad "old bundle step 0: $r1/$r2 $(grep -hE 'QC flags|Sex check' <<< "$o1$o2")"
# SEX_CODES: the coding is checked, never guessed
awk -F'\t' -v OFS='\t' 'NR > 1 {$10 = ($10 == 1 ? "M" : "F")} {print}' "${QB}/phenotypes/phenotypes.tsv" > "${W}/pheno_mf.tsv"
o1="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" PHENO_IN="${W}/pheno_mf.tsv" "$L" --dry-run 2>&1)"; r1=$?
rm -rf "${C:?}/results"; o2="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" PHENO_IN="${W}/pheno_mf.tsv" "$L" 2>&1)"; r2=$?
o3="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" PHENO_IN="${W}/pheno_mf.tsv" SEX_CODES=male:M,female:F "$L" --dry-run 2>&1)"; r3=$?
[[ $r1 -eq 0 && $r2 -eq 2 && $r3 -eq 0 ]] \
    && has "$o1" "WARNING: SEX_COL=sex: 8 value(s) of ${W}/pheno_mf.tsv are not coded by SEX_CODES=male:1,female:2, e.g. 'M' (sample S001): set SEX_CODES to the phenotype file's coding" \
    && has "$o2" "REFUSED: SEX_COL=sex: 8 value(s) of ${W}/pheno_mf.tsv are not coded by SEX_CODES=male:1,female:2" && [[ ! -e "${C}/results/run_record" ]] \
    && ! has "$o3" "WARNING" && has "$o3" "Sex check: 4 sample(s) to review" \
    && ok "SEX_CODES: a phenotype file coded M/F against the default 1/2: the dry run warns, a launch refuses before anything is queued (a review on the wrong coding lists the wrong people); SEX_CODES=male:M,female:F reads it" \
    || bad "sex codes: $r1/$r2/$r3 $(grep -hE 'SEX_|WARNING|REFUSED' <<< "$o1$o2$o3" | head -4)"
# The coding the owner confirmed on 4 Dec 2026 (REDIAL: 1 = male, 2 = female, the default): a file coded so, with one stray
# value or two (0, PLINK's "unknown", is not read as unknown unless SEX_CODES says so), is refused at launch, naming the
# first value and its sample; NA and empty are unknown and pass (column 3 is sample_id, column 10 sex)
awk -F'\t' -v OFS='\t' 'NR > 1 && $3 == "S003" {$10 = "0"} NR > 1 && $3 == "S006" {$10 = "3"} {print}' "${QB}/phenotypes/phenotypes.tsv" > "${W}/pheno_stray.tsv"
awk -F'\t' -v OFS='\t' 'NR > 1 && $3 == "S003" {$10 = "NA"} NR > 1 && $3 == "S004" {$10 = ""} {print}' "${QB}/phenotypes/phenotypes.tsv" > "${W}/pheno_na.tsv"
o1="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" PHENO_IN="${W}/pheno_stray.tsv" "$L" --dry-run 2>&1)"; r1=$?
rm -rf "${C:?}/results"; o2="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" PHENO_IN="${W}/pheno_stray.tsv" "$L" 2>&1)"; r2=$?
o3="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" PHENO_IN="${W}/pheno_na.tsv" "$L" --dry-run 2>&1)"; r3=$?
[[ $r1 -eq 0 && $r2 -eq 2 && $r3 -eq 0 ]] \
    && has "$o1" "WARNING: SEX_COL=sex: 2 value(s) of ${W}/pheno_stray.tsv are not coded by SEX_CODES=male:1,female:2, e.g. '0' (sample S003): set SEX_CODES to the phenotype file's coding" \
    && has "$o2" "REFUSED: SEX_COL=sex: 2 value(s) of ${W}/pheno_stray.tsv are not coded by SEX_CODES=male:1,female:2, e.g. '0' (sample S003)" && [[ ! -e "${C}/results/run_record" ]] \
    && ! has "$o3" "SEX_COL=sex:" && ! has "$o3" "WARNING" \
    && has "$o3" "Sex check: 4 sample(s) to review in results/qc/sex_review.tsv: 2 flagged by the harmonization sex check (PROBLEM), 3 whose genotype sex is not the phenotype file's sex (1 of them ambiguous), 1 both; qc/sex_check.tsv: 8 samples, OK 4, PROBLEM 2, NO_REPORTED_SEX 1, TOO_FEW_X_SNPS 1 (no genotype sex: not compared); sex compared for 5 (2 agree), unknown for 2" \
    && ok "SEX_CODES default (this study's 1 = male, 2 = female, confirmed 4 Dec 2026): a 1/2 file with two stray values (0, 3) is refused at launch before anything is queued, naming the first value and its sample (the dry run warns); NA and empty are unknown and pass (not compared, counted)" \
    || bad "sex codes, stray values: $r1/$r2/$r3 $(grep -hE 'SEX_|WARNING|REFUSED|Sex check' <<< "$o1$o2$o3" | head -4)"
o1="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" SEX_CODES=male:2,female:1 "$L" --dry-run 2>&1)"
o2="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" SEX_CODES=man:1,female:2 "$L" --dry-run 2>&1)"
o3="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" SEX_COL=gender "$L" --dry-run 2>&1)"
has "$o1" "WARNING: the genotype sex disagrees with sex for 4 of the 7 samples compared: is SEX_CODES=male:2,female:1 the phenotype file's coding the right way round?" \
    && has "$o2" "WARNING: SEX_CODES=man:1,female:2: man is not male, female or unknown" \
    && has "$o3" "WARNING: the phenotype file ${QB}/phenotypes/phenotypes.tsv has no column gender (SEX_COL): the sex review lists the harmonization check's PROBLEM samples only" \
    && has "$o3" "Sex check: 2 sample(s) to review in results/qc/sex_review.tsv: 2 flagged by the harmonization sex check (PROBLEM), 0 whose genotype sex" \
    && ok "SEX_CODES the wrong way round: a warning (most compared samples disagree); a key other than male / female / unknown: a problem; a SEX_COL the phenotype file lacks: a warning, the PROBLEM samples only" \
    || bad "sex codes 2: $(grep -hE 'WARNING|Sex check' <<< "$o1$o2$o3" | head -5)"

# The exclusion list: the helper writes it from the review; the launch checks it, keeps it, and every step applies it
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" "$L" >/dev/null 2>&1)          # the review of the bundle with the sex check
mx() { (cd "$C" && bash bin/make_exclusion_list.sh "$@" 2>&1); }
rm -f "${C}"/data/ex_*.tsv
o1="$(mx --ids S002,S006 --out data/ex_a.tsv)"; r1=$?
o2="$(mx --ids S001,S999 --out data/ex_b.tsv)"; r2=$?
o3="$(mx --ids S008 --out data/ex_a.tsv)"; r3=$?
o4="$(mx --ids S008,S002 --append --out data/ex_a.tsv)"; r4=$?
[[ $r1 -eq 0 && $r2 -eq 2 && $r3 -eq 2 && $r4 -eq 0 && ! -e "${C}/data/ex_b.tsv" ]] \
    && has "$o1" "wrote 2 sample(s) to data/ex_a.tsv: S002, S006" && has "$o1" "EXCLUDE_SAMPLES = data/ex_a.tsv in config/gwas_settings.txt" \
    && has "$o2" "REFUSED: not in the sex review ${C}/results/qc/sex_review.tsv: S001, S999 (only its samples can be taken" \
    && has "$o3" "REFUSED: data/ex_a.tsv exists (--append adds to it, --force replaces it)" \
    && has "$o4" "added 1 sample(s) to data/ex_a.tsv: S008" && has "$o4" "already in the list, kept as they were: S002" \
    && [[ "$(bash -c 'source "$1/bin/slurm_utils.sh"; exclusion_rows "$2" | cut -f1 | paste -sd, -' _ "$C" "${C}/data/ex_a.tsv")" == "S002,S006,S008" ]] \
    && grep -q $'^S006\tsex review (phenotype): the genotypes say male (chromosome X F 0.95), but the phenotype file says female' "${C}/data/ex_a.tsv" \
    && ok "bin/make_exclusion_list.sh: --ids S002,S006 writes them with the review's reasons; IDs not in the review refused (nothing written); an existing list refused without --append; --append adds S008, keeps S002 as it was" \
    || bad "make_exclusion_list: $r1/$r2/$r3/$r4 $o1 | $o2 | $o3 | $o4"
o1="$(mx --all --force --reason 'owner: sex mismatch' --out data/ex_all.tsv)"; r1=$?
[[ $r1 -eq 0 && "$(grep -c $'\towner: sex mismatch$' "${C}/data/ex_all.tsv")" -eq 4 ]] && has "$o1" "wrote 4 sample(s) to data/ex_all.tsv: S002, S005, S006, S008" \
    && ok "bin/make_exclusion_list.sh --all --reason: every sample of the review, each with the reason given" || bad "make_exclusion_list --all: $r1 $o1"
printf 'sample_id\treason\nS002\tsex review\nS999 typo\n' > "${C}/data/ex_bad.tsv"
printf 'S002\nS006 again\nS002\n' > "${C}/data/ex_dup.tsv"; printf 'sample_id\treason\n' > "${C}/data/ex_empty.tsv"
lx() { (cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" RUN_LABEL=sex_excl "$@" "$L" --dry-run 2>&1); }
o1="$(lx EXCLUDE_SAMPLES=data/ex_bad.tsv)"; o2="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" RUN_LABEL=sex_excl EXCLUDE_SAMPLES=data/ex_bad.tsv "$L" 2>&1)"; r2=$?
o3="$(lx EXCLUDE_SAMPLES=data/ex_dup.tsv)"; o4="$(lx EXCLUDE_SAMPLES=data/ex_empty.tsv)"; o5="$(lx EXCLUDE_SAMPLES=data/ex_none.tsv)"
o6="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" EXCLUDE_SAMPLES=data/ex_a.tsv "$L" --dry-run 2>&1)"; r6=$?
[[ $r2 -eq 2 && $r6 -eq 2 && ! -e "${C}/results/sex_excl/run_record" ]] \
    && has "$o1" "WARNING: EXCLUDE_SAMPLES=data/ex_bad.tsv: 1 ID(s) are not samples of the cohort (${QB}/genotypes/cohort.hardcall.maf01.fam): S999 (line 3) (a typo, or a list made for another bundle?) (a launch would refuse)" \
    && has "$o2" "REFUSED: EXCLUDE_SAMPLES=data/ex_bad.tsv: 1 ID(s) are not samples of the cohort" \
    && has "$o3" "EXCLUDE_SAMPLES=data/ex_dup.tsv: ${C}/data/ex_dup.tsv line 3: sample S002 is listed twice (also line 1)" \
    && has "$o4" "${C}/data/ex_empty.tsv lists no sample (unset EXCLUDE_SAMPLES to leave nobody out)" && has "$o5" "${C}/data/ex_none.tsv does not exist or cannot be read" \
    && has "$o6" "REFUSED: EXCLUDE_SAMPLES=data/ex_a.tsv, but this study's primary analysis has EXCLUDE_SAMPLES=(empty: nobody) (${C}/config/gwas_settings.txt): put the list in the settings file" \
    && ok "EXCLUDE_SAMPLES: an ID not in the cohort (the bundle's .fam), named with its line: the dry run warns, a launch refuses before queuing; an ID twice, an empty list, a missing file: problems; another list than the settings file's without a RUN_LABEL: refused" \
    || bad "exclusion refusals: $r2/$r6 $(grep -hE 'EXCLUDE_SAMPLES' <<< "$o1$o2$o3$o4$o5$o6" | head -6)"
# a launch with the list, every job run by the fake sbatch (one stratum, os): the run record keeps it, every step gets it
printf 'sample_id\treason\nS002\tsex review: genotype male, phenotype female\nS006\n' > "${C}/data/ex_c.tsv"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$QB" STRATA_LIST=EUR TRAITS_LIST=os EXCLUDE_SAMPLES=data/ex_c.tsv RUN_LABEL=sex_excl FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
RX="$(ls -d "${C}"/results/sex_excl/run_record/*/ 2>/dev/null | head -1)"; RX="${RX%/}"; XF="${RX}/excluded_samples.tsv"
MD5="$(printf 'S002\nS006\n' | md5sum | cut -d' ' -f1)"
[[ $rc -eq 0 ]] && [[ "$(grep -v '^##' "$XF" 2>/dev/null)" == $'sample_id\treason\nS002\tsex review: genotype male, phenotype female\nS006\t(no reason given)' ]] \
    && grep -qx "## ids_md5=${MD5}" "$XF" && grep -qx "## source=${C}/data/ex_c.tsv (EXCLUDE_SAMPLES, set by environment)" "$XF" \
    && grep -qP "^EXCLUDE_SAMPLES\tdata/ex_c.tsv\tenvironment$" "${RX}/params.tsv" \
    && grep -qP "^EXCLUDED_SAMPLES\t2 sample\(s\) of ${C}/data/ex_c.tsv \(ids md5 ${MD5}; 2 of them in this launch's sex review\) leave the GWAS, the unrelated sets, GxG and PRS validation" "${RX}/params.tsv" \
    && has "$out" "Excluded:  EXCLUDE_SAMPLES: 2 sample(s) of ${C}/data/ex_c.tsv" && has "$out" "every job reads ${XF}" \
    && [[ "$(grep -l -- "--sample_exclusions ${XF} " "${C}"/logs/gwas_os_EUR_*.out 2>/dev/null | wc -l)" -eq 22 ]] \
    && grep -q -- "--sample_exclusions ${XF}" <<< "$(awk -F'\t' '$1 == "unrelated_set" {print $10}' "${RX}/trace.tsv" 2>/dev/null)" \
    && ok "a launch with EXCLUDE_SAMPLES (and a RUN_LABEL): the run record keeps the list, each ID with its reason ('(no reason given)'), its source and the md5 of its IDs; params.tsv EXCLUDE_SAMPLES and EXCLUDED_SAMPLES; all 22 GWAS tasks and step 1a get --sample_exclusions with that copy" \
    || bad "exclusion launch: rc=$rc $(grep -hE 'Excluded|REFUSED|ERROR' <<< "$out" | head -3) | $(head -3 "$XF" 2>&1)"
S="$(sed -n '/^## Step 0: the QC flags, the sex review and the sample exclusions$/,/^## Lead SNPs/p' "${RX}/summary.md" 2>&1)"
has "$S" "- EXCLUDED_SAMPLES: 2 sample(s) of ${C}/data/ex_c.tsv" && has "$S" "| S002 | sex review: genotype male, phenotype female |" && has "$S" "| S006 | (no reason given) |" \
    && has "$S" "- SEX_REVIEW: 4 sample(s) to review" && has "$S" "- QC_FLAGS: samples 2 flagged and kept" \
    && ok "summary.md: a section on step 0 with QC_FLAGS, SEX_REVIEW, EXCLUDED_SAMPLES and every excluded sample with its reason" || bad "summary step 0: $S"
if [[ -n "${REAL_RSCRIPT}" ]]; then
    grep -q '^## sample_exclusion=EXCLUDE_SAMPLES excluded_samples.tsv: 2 sample(s) listed (ids md5 '"${MD5}"'); 2 of them among the 8 samples here, left out$' "${RX}/relatedness.tsv" \
        && awk -F'\t' '!/^#/ && $1 == "EUR" {f = 1; n = $2} END {exit !(f && n == 2)}' "${RX}/relatedness.tsv" \
        && ok "step 1a (real R): neither listed sample is a candidate (EUR 3 -> 2 candidates); relatedness.tsv says so ('## sample_exclusion=', the ids md5)" \
        || bad "step 1a exclusion: $(grep -E '^## (sample_exclusion|candidates)=' "${RX}/relatedness.tsv" 2>&1) $(grep -v '^#' "${RX}/relatedness.tsv" 2>&1 | head -3)"
    md5r="$("${REAL_RSCRIPT}" -e 'source(file.path(commandArgs(TRUE)[1], "bin", "qc_assert.R")); cat(exclusion_ids_md5(read_sample_exclusions(commandArgs(TRUE)[2])$sample_id))' "$C" "${C}/data/ex_a.tsv" 2>&1)"
    md5b="$(bash -c 'source "$1/bin/slurm_utils.sh"; exclusion_ids_md5 "$2"' _ "$C" "${C}/data/ex_a.tsv")"
    [[ -n "$md5b" && "$md5r" == "$md5b" ]] && ok "the ids md5: bin/qc_assert.R and bin/slurm_utils.sh read a list the same way and give the same digest (${md5b})" || bad "md5 parity: R '$md5r' bash '$md5b'"
fi
# GxG and PRS validation get the list; the launch's copy when there is one (BINARY_RELATEDNESS=grm: no step 1a
# decision file is needed for this check of the exclusion arguments; the binary rule has its own tests)
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/logs"; mkdir -p "${C}/results/gwas/mrd" "${C}/logs"; echo x | gzip > "${C}/results/gwas/mrd/EUR.sumstats.gz"
gp() { (cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" LOG_DIR="${C}/logs" FAKE_SBATCH_RUN=1 "$@" 2>&1 | head -1); }
j1="$(gp EXCLUDE_SAMPLES=data/ex_c.tsv BINARY_RELATEDNESS=grm sbatch --parsable --array=0 --output="${C}/logs/gxgx_%A_%a.out" slurm/submit_gxg_array.sh mrd binary)"
j2="$(gp GWAS_EXCLUDE_FILE="$XF" EXCLUDE_SAMPLES=data/ex_c.tsv BINARY_RELATEDNESS=grm sbatch --parsable --output="${C}/logs/prsx_%A_%a.out" slurm/submit_prs_array.sh mrd)"
j3="$(gp BINARY_RELATEDNESS=grm sbatch --parsable --array=0 --output="${C}/logs/gxgn_%A_%a.out" slurm/submit_gxg_array.sh mrd binary)"
grep -q -- "--het_flags ${C}/data/handoff/qc/heterozygosity_flags.tsv --het_exclude outliers --sample_exclusions ${C}/data/ex_c.tsv --covariates" "${C}/logs/gxgx_${j1}_0.out" \
    && grep -q -- "--sample_exclusions ${XF}" "${C}/logs/prsx_${j2}_1.out" && grep -q 'stub Rscript' "${C}/logs/gxgn_${j3}_0.out" && ! grep -q -- '--sample_exclusions' "${C}/logs/gxgn_${j3}_0.out" \
    && ok "GxG and PRS validation: --sample_exclusions with EXCLUDE_SAMPLES (relative: from the repo root), the launch's copy (GWAS_EXCLUDE_FILE) when there is one; none without a list" \
    || bad "gxg/prs exclusion args: $(grep -h 'stub Rscript' "${C}/logs/gxgx_${j1}_0.out" "${C}/logs/prsx_${j2}_1.out" 2>&1 | head -2)"
# STEP 2b: each stratum's table must have been made with this launch's list
mkdir -p "${C}/results/gwas/os"; rm -f "${C}"/results/gwas/os/*.sumstats.gz
sx_line() { printf '## sample_exclusion=EXCLUDE_SAMPLES excluded_samples.tsv: 2 sample(s) listed (ids md5 %s); 1 of them among the 3 samples here, left out\n' "$1"; }
for s in AFR EUR; do { printf '## stratum=%s\n' "$s"; sx_line "$MD5"; printf 'CHR\tPOS\tID\n'; } | gzip > "${C}/results/gwas/os/${s}.sumstats.gz"; done
mg() { local o j; o="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" LOG_DIR="${C}/logs" FAKE_SBATCH_RUN=1 "$@" sbatch --parsable --output="${C}/logs/mmx_%j.out" slurm/submit_mrmega.sh os 2>&1)"; j="$(head -1 <<< "$o")"; cat "${C}/logs/mmx_${j}.out"; }
o1="$(mg GWAS_EXCLUDE_FILE="$XF")"
{ printf '## stratum=AFR\n'; sx_line 0123456789abcdef0123456789abcdef; printf 'CHR\tPOS\tID\n'; } | gzip > "${C}/results/gwas/os/AFR.sumstats.gz"
o2="$(mg GWAS_EXCLUDE_FILE="$XF")"
{ printf '## stratum=AFR\nCHR\tPOS\tID\n'; } | gzip > "${C}/results/gwas/os/AFR.sumstats.gz"
o3="$(mg GWAS_EXCLUDE_FILE="$XF")"; o4="$(mg)"
has "$o1" "MR-MEGA os: every stratum's table was made with this launch's sample exclusions (${XF}, ids md5 ${MD5})" \
    && has "$o2" "ERROR: ${C}/results/gwas/os/AFR.sumstats.gz was not made with this launch's sample exclusions (its list: 0123456789abcdef0123456789abcdef; this launch: ${MD5}, ${XF}; EXCLUDE_SAMPLES)" \
    && has "$o3" "AFR.sumstats.gz was not made with this launch's sample exclusions (its list: none; this launch: ${MD5}" \
    && has "$o4" "ERROR: ${C}/results/gwas/os/EUR.sumstats.gz was not made with this launch's sample exclusions (its list: ${MD5}; this launch: none" \
    && ok "STEP 2b (the MR-MEGA inputs): every stratum's '## sample_exclusion=' names this launch's list: passes; another list, no line with a list, or a list without one: refused, naming the table" \
    || bad "mrmega exclusion: $(grep -h 'sample exclusions' <<< "$o1$o2$o3$o4" | head -4)"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
# the R steps themselves (real R): the adapter and PRS validation leave the listed samples out, counted
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/excl"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 30 AFR,EUR >/dev/null
    printf 'sample_id\treason\nT0001\tsex review\nT0002 phenotype female, genotypes male\nX9999\tnot in this analysis\n' > "${TD}/ex.tsv"
    xa() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --mac_min 3 "$@" 2>&1); }
    o1="$(xa --sample_exclusions ex.tsv --output_prefix x/chr22)"; r1=$?; o2="$(xa --output_prefix n/chr22)"; r2=$?
    H1="$(zcat "${TD}/x/chr22.tractor_genesis.tsv.gz" 2>&1 | grep '^##')"; H2="$(zcat "${TD}/n/chr22.tractor_genesis.tsv.gz" 2>&1 | grep '^##')"
    XM="$(printf 'T0001\nT0002\nX9999\n' | md5sum | cut -d' ' -f1)"
    [[ $r1 -eq 0 && $r2 -eq 0 ]] && grep -qx '## n=118' <<< "$H1" && grep -qx '## n=120' <<< "$H2" \
        && grep -qxF "## sample_exclusion=EXCLUDE_SAMPLES ex.tsv: 3 sample(s) listed (ids md5 ${XM}); 2 of them among the 120 samples here, left out" <<< "$H1" \
        && ! grep -q '^## sample_exclusion=' <<< "$H2" \
        && grep -qx $'n_excluded_samples\t2' "${TD}/x/chr22.run_counts.tsv" && grep -qx $'n_excluded_samples\t0' "${TD}/n/chr22.run_counts.tsv" \
        && grep -q $'^sample_exclusion\tTOY\tos\t22\t120\t118\t2\tEXCLUDE_SAMPLES ex.tsv' "${TD}"/qc/accounting.d/*.tsv \
        && ok "adapter (real R): --sample_exclusions leaves T0001 and T0002 out (n 120 -> 118; X9999, not here, counted as listed), '## sample_exclusion=' with the ids md5, accounting step sample_exclusion, n_excluded_samples; without a list no such line" \
        || bad "adapter exclusion: $r1/$r2 $(grep -i 'exclu\|error' <<< "$o1" | head -3) | $H1"
    o3="$(printf 'T0001\nT0001\n' > "${TD}/dup.tsv"; xa --sample_exclusions dup.tsv --output_prefix d/chr22)"; r3=$?
    [[ $r3 -ne 0 ]] && has "$o3" "sample exclusions: dup.tsv line 2: sample T0001 is listed twice (also line 1)" \
        && ok "adapter: a list naming a sample twice stops the task, naming the line" || bad "adapter dup list: $r3 $(tail -2 <<< "$o3")"
    awk -F'\t' 'NR == 1 {print "#IID\tSCORE1_AVG"; next} {print $2 "\t" (NR % 7) / 7}' "${TD}/toy.phenotypes.tsv" > "${TD}/m.a.scores.sscore"
    o4="$(cd "$TD" && GWAS_QC_DIR="${TD}/qcp" "${REAL_RSCRIPT}" "${C}/bin/calculate_prs_admixed.R" --method validate --phenotype toy.phenotypes.tsv --trait os --trait_type survival \
            --time_col os_time --event_col os_event --sample_exclusions ex.tsv --output_prefix vx 2>&1)"; r4=$?
    a4="$(cat "${TD}/vx.validation_analysis.tsv" 2>/dev/null)"
    [[ $r4 -eq 0 ]] && grep -qP '^n_phenotype_rows\t118$' <<< "$a4" && grep -qP "^sample_exclusion\tEXCLUDE_SAMPLES ex.tsv: 3 sample\(s\) listed \(ids md5 ${XM}\); 2 of them among the 120 samples here, left out$" <<< "$a4" \
        && grep -q $'^prs_validation_sample_exclusion\tNA\tNA\tNA\t120\t118\t2\t' "${TD}"/qcp/accounting.d/*.tsv \
        && ok "PRS validation (real R): --sample_exclusions leaves the two listed samples out (120 -> 118), counted, and validation_analysis.tsv says so" \
        || bad "prs exclusion: $r4 $(tail -3 <<< "$o4") | $a4"
fi
rm -f "${C}"/data/ex_*.tsv

section "Study term of the survival models (1 Dec 2026): strata(study group) the main model, the covariate form for the lead SNPs, small study groups merged by enrolment period"
# The settings, the task command lines and the launch (no R needed)
out="$(SETTINGS_FILE=none bash -c 'source "$1/bin/run_record.sh"; printf "%s|%s|%s|[%s]" "$(rr_default COX_STUDY_TERM)" "$(rr_default MIN_EVENTS_PER_STUDY)" "$(rr_default STUDY_MERGE_OVERLAP)" "$(rr_default STUDY_PERIODS)"' _ "$C")"
o2="$(bash -c 'source "$1/bin/run_record.sh"; printf "%s|%s|%s|[%s]" "$(rr_default COX_STUDY_TERM)" "$(rr_default MIN_EVENTS_PER_STUDY)" "$(rr_default STUDY_MERGE_OVERLAP)" "$(rr_default STUDY_PERIODS)"' _ "$C")"
[[ "$out" == "none|10|share|[]" && "$o2" == "strata|10|share|[config/study_periods.tsv]" ]] && grep -qx $'study_group\tenrol_start\tenrol_end' "${C}/config/study_periods.template.tsv" \
    && [[ "$(grep -v '^#' "${C}/config/study_periods.template.tsv" | wc -l)" -eq 1 ]] \
    && [[ "$(grep -v '^#' "${C}/config/study_periods.tsv" | cut -f1 | tr '\n' ' ')" == "study_group COG_P9900 COG_AALL0232_0331 SJ_TXV REDIAL " ]] \
    && ok "COX_STUDY_TERM: built-in none, this study strata; MIN_EVENTS_PER_STUDY 10; STUDY_MERGE_OVERLAP share; STUDY_PERIODS built-in unset, this study config/study_periods.tsv (its four study groups); the template has the three columns and no row" || bad "study defaults: $out / $o2"
out="$(cd /tmp && DRY_RUN=1 bash "$G" EUR efs survival 2>&1)"; cmd="$(grep '^\[DRY-RUN\] Rscript' <<< "$out")"
o2="$(cd /tmp && DRY_RUN=1 STUDY_PERIODS= STUDY_MERGE_OVERLAP=years bash "$G" EUR efs survival 2>&1)"; c2="$(grep '^\[DRY-RUN\] Rscript' <<< "$o2")"
has "$cmd" "--time_origin eoi --eoi_col eoi_day --study_term strata --study_col study_group --min_events_per_study 10 --study_merge_overlap share --study_sensitivity_p 1e-5 " \
    && has "$cmd" "--study_periods ${C}/config/study_periods.tsv " && has "$c2" "--study_merge_overlap years " && ! has "$c2" "--study_periods" \
    && ok "survival task: --study_term strata --study_col study_group --min_events_per_study 10 --study_merge_overlap share, the lead SNPs at LEAD_SNP_P (1e-5), this study's --study_periods (from the repo root); STUDY_MERGE_OVERLAP=years reaches it; STUDY_PERIODS empty: no --study_periods" || bad "study flags: $cmd // $c2"
out="$(cd /tmp && DRY_RUN=1 STUDY_PERIODS=config/sp.tsv bash "$G" EUR efs survival 2>&1)"; o2="$(cd /tmp && DRY_RUN=1 COX_STUDY_TERM=none bash "$G" EUR efs survival 2>&1)"
has "$out" "--study_periods ${C}/config/sp.tsv " && ! has "$o2" "--study_" \
    && ok "STUDY_PERIODS (relative: from the repo root) reaches the task; COX_STUDY_TERM=none: no study flag at all" || bad "periods flag: $(grep -o -- '--study.*' <<< "$out$o2")"
same=1
for t in "mrd binary" "mrd_level quantitative"; do
    a="$(cd /tmp && DRY_RUN=1 COX_STUDY_TERM=strata bash "$G" EUR $t 2>&1)"; b="$(cd /tmp && DRY_RUN=1 COX_STUDY_TERM=none MIN_EVENTS_PER_STUDY=3 STUDY_MERGE_OVERLAP=years STUDY_PERIODS=x.tsv bash "$G" EUR $t 2>&1)"
    [[ "$a" == "$b" ]] && ! has "$a" "--study_" || same=0
done
[[ $same == 1 ]] && ok "binary and quantitative tasks unchanged: no study flag, identical whatever COX_STUDY_TERM, MIN_EVENTS_PER_STUDY, STUDY_MERGE_OVERLAP or STUDY_PERIODS say" || bad "binary / quantitative tasks changed by the study term"
out="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ! has "$out" "WARNING" && grep -qP '^  COX_STUDY_TERM\tstrata\tsettings$' <<< "$out" && grep -qP '^  MIN_EVENTS_PER_STUDY\t10\tsettings$' <<< "$out" \
    && grep -qP '^  STUDY_MERGE_OVERLAP\tshare\tsettings$' <<< "$out" && grep -qP '^  STUDY_PERIODS\tconfig/study_periods.tsv\tsettings$' <<< "$out" \
    && grep -qP '^  SURVIVAL_STUDY_TERM\tstrata: the main model is Cox stratified on study_group .*merged with the study period closest to its own \(STUDY_MERGE_OVERLAP=share; STUDY_PERIODS=config/study_periods.tsv\)\tderived$' <<< "$out" \
    && has "$out" "Study term: COX_STUDY_TERM=strata: strata: the main model is Cox stratified on study_group" \
    && ok "default dry run: params.tsv has COX_STUDY_TERM strata, MIN_EVENTS_PER_STUDY 10, STUDY_MERGE_OVERLAP share, STUDY_PERIODS config/study_periods.tsv (settings) and SURVIVAL_STUDY_TERM, the study term in words; the launch log says it; no warning (the table has a row for every study group)" || bad "launch: rc=$rc $(grep -i 'study\|WARNING' <<< "$out" | head -5)"
out="$(cd /tmp && env "${SITE[@]}" COX_STUDY_TERM=covariate "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" COX_STUDY_TERM=covariate RUN_LABEL=study_covariate "$L" --dry-run 2>&1)"; rc2=$?
# no survival trait: mrd_level alone, the one non-survival trait this study declares since 11 Dec 2026 (D1; it was mrd,mrd_level)
o3="$(cd /tmp && env "${SITE[@]}" COX_STUDY_TERM=none TRAITS_LIST=mrd_level "$L" --dry-run 2>&1)"; rc3=$?
[[ $rc -eq 2 && $rc2 -eq 0 && $rc3 -eq 0 ]] && has "$out" "REFUSED: COX_STUDY_TERM=covariate, but this study's main survival model has the study term strata (${C}/config/gwas_settings.txt): run it with a RUN_LABEL" \
    && has "$o2" "Study term: COX_STUDY_TERM=covariate: covariate: the main model has study_group as a factor covariate" && ! has "$o3" "Study term:" \
    && ok "COX_STUDY_TERM other than the settings file's: refused without a RUN_LABEL (it would overwrite the main results), accepted with one; no survival trait: nothing to refuse" || bad "study label: $rc/$rc2/$rc3 $(grep REFUSED <<< "$out$o2$o3")"
out="$(cd /tmp && env "${SITE[@]}" COX_STUDY_TERM=bogus MIN_EVENTS_PER_STUDY=0 STUDY_MERGE_OVERLAP=jaccard "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" COX_STRATA=study_group COX_EXTRA_COVARIATES= "$L" --dry-run 2>&1)"; rc2=$?
o3="$(cd /tmp && env "${SITE[@]}" COX_EXTRA_COVARIATES=mrd_level,study_group "$L" --dry-run 2>&1)"; rc3=$?
o4="$(cd /tmp && env "${SITE[@]}" COVARIATES=sex,age_at_diagnosis,study_group "$L" --dry-run 2>&1)"; rc4=$?
[[ $rc -eq 2 && $rc2 -eq 2 && $rc3 -eq 2 && $rc4 -eq 2 ]] && has "$out" "REFUSED: COX_STUDY_TERM=bogus; use strata, covariate or none" && has "$out" "REFUSED: MIN_EVENTS_PER_STUDY=0; use a whole number >= 1" && has "$out" "REFUSED: STUDY_MERGE_OVERLAP=jaccard; use share or years" \
    && has "$o2" "REFUSED: COX_STRATA=study_group is the study column, which COX_STUDY_TERM=strata already puts in the survival model" \
    && has "$o3" "REFUSED: COX_EXTRA_COVARIATES names study_group, the study column" && has "$o4" "REFUSED: COVARIATES names study_group, the study column" \
    && ok "refused before anything is queued: COX_STUDY_TERM / MIN_EVENTS_PER_STUDY / STUDY_MERGE_OVERLAP outside their domains; the study column also COX_STRATA, COX_EXTRA_COVARIATES or COVARIATES" || bad "study refusals: $rc/$rc2/$rc3/$rc4 $(grep REFUSED <<< "$out$o2$o3$o4")"
# STUDY_PERIODS checked at launch (the adapter checks it again)
printf 'study_group\tenrol_start\tenrol_end\nCOG_P9900\t1996\t2000\nSJ_TXV\t2000-13\t2007\n' > "${C}/config/sp_bad.tsv"
printf 'study_group\tenrol_start\tenrol_end\nCOG_P9900\t1996\t2000\nSJ_TXV\t2000\t2007\n' > "${C}/config/sp_part.tsv"
printf '# periods\nstudy_group\tenrol_start\tenrol_end\nCOG_P9900\t1996\t2000\nCOG_AALL0232_0331\t2002\t2006-06\nSJ_TXV\t2000-01-01\t2007-12-31\nREDIAL\t2009\t2014\n' > "${C}/config/sp_ok.tsv"
o1="$(cd /tmp && env "${SITE[@]}" STUDY_PERIODS=config/nope.tsv "$L" --dry-run 2>&1)"; r1=$?
o2="$(cd /tmp && env "${SITE[@]}" STUDY_PERIODS=config/nope.tsv "$L" 2>&1)"; r2=$?
o3="$(cd /tmp && env "${SITE[@]}" STUDY_PERIODS=config/study_periods.template.tsv "$L" --dry-run 2>&1)"
o4="$(cd /tmp && env "${SITE[@]}" STUDY_PERIODS=config/sp_bad.tsv "$L" --dry-run 2>&1)"
[[ $r1 -eq 0 && $r2 -eq 2 && ! -d "${C}/results/run_record" ]] && has "$o1" "WARNING: STUDY_PERIODS=config/nope.tsv: ${C}/config/nope.tsv is missing or empty (start from config/study_periods.template.tsv) (a launch would refuse)" \
    && has "$o2" "REFUSED: STUDY_PERIODS=config/nope.tsv" && has "$o3" "it lists no study group (a header only: copy config/study_periods.template.tsv and fill it in)" \
    && has "$o4" "sp_bad.tsv line 3: SJ_TXV: enrol_start \"2000-13\" / enrol_end \"2007\": use a year (2004), a year and month (2004-06) or an ISO date (2004-06-30)" \
    && ok "STUDY_PERIODS checked at launch: a missing file (the dry run warns, a launch refuses before queuing), the template itself (no row), a value that is no year or date (naming the line)" || bad "periods at launch: $r1/$r2 $(grep -h 'STUDY_PERIODS' <<< "$o1$o2$o3$o4" | head -4)"
o1="$(cd /tmp && env "${SITE[@]}" STUDY_PERIODS=config/sp_part.tsv "$L" --dry-run 2>&1)"; r1=$?; o2="$(cd /tmp && env "${SITE[@]}" STUDY_PERIODS=config/sp_ok.tsv "$L" --dry-run 2>&1)"; r2=$?
# no survival trait: mrd_level alone (it was mrd,mrd_level before 11 Dec 2026, D1); r3 and the Traits line show the dry run
# got as far as reading the settings, so the absent warning is not an early refusal
o3="$(cd /tmp && env "${SITE[@]}" STUDY_PERIODS=config/nope.tsv TRAITS_LIST=mrd_level "$L" --dry-run 2>&1)"; r3=$?
[[ $r1 -eq 0 && $r2 -eq 0 && $r3 -eq 0 ]] && has "$o1" "WARNING: STUDY_PERIODS=config/sp_part.tsv has no row for the study group REDIAL (in ${C}/data/handoff/phenotypes/phenotypes.tsv): an analysis with REDIAL that needs a merge stops, naming it" \
    && has "$o1" "no row for the study group COG_AALL0232_0331" && ! has "$o2" "WARNING" && ! has "$o3" "WARNING: STUDY_PERIODS" && grep -qx 'Traits:    mrd_level' <<< "$o3" \
    && ok "a periods table without a row for a study group of the phenotype file: a warning naming it (only an analysis needing a merge stops); a complete one: none; no survival trait: not read" || bad "periods rows: $(grep -h WARNING <<< "$o1$o2$o3" | head -3)"
cut -f1-15 "${C}/data/handoff/phenotypes/phenotypes.tsv" > "${W}/no_study_group.tsv"
out="$(cd /tmp && env "${SITE[@]}" PHENO_IN="${W}/no_study_group.tsv" REQUIRED_COLUMNS=protocol "$L" 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" PHENO_IN="${W}/no_study_group.tsv" REQUIRED_COLUMNS=protocol COX_STUDY_TERM=none RUN_LABEL=nostudy "$L" --dry-run 2>&1)"
[[ $rc -eq 2 ]] && has "$out" "REFUSED: efs: column study_group is not in ${W}/no_study_group.tsv" && ! has "$o2" "column study_group" \
    && ok "a phenotype file without study_group: a launch with the study term refuses, naming the trait; with COX_STUDY_TERM=none it is not needed" || bad "no study column: rc=$rc $(grep -h 'study_group' <<< "$out$o2" | head -2)"
rm -rf "${W}/sgb"; cp -r "${C}/data/handoff" "${W}/sgb"; cut -f1-15 "${C}/data/handoff/phenotypes/phenotypes.tsv" > "${W}/sgb/phenotypes/phenotypes.tsv"
awk -F'\t' -v OFS='\t' -v b="$(stat -c %s "${W}/sgb/phenotypes/phenotypes.tsv")" '$1 == "phenotypes/phenotypes.tsv" {$3 = b} {print}' "${W}/sgb/manifest.tsv" > "${W}/sgb/m.tmp" && mv "${W}/sgb/m.tmp" "${W}/sgb/manifest.tsv"
out="$(env REQUIRED_COLUMNS=protocol EOI_PROTOCOL_DAY= COLUMN_LEVELS=mrd_level:1/2/3/4 "${C}/bin/check_handoff_bundle.sh" "${W}/sgb" --no-sha --allow-missing-tools 2>&1)"; rc=$?
o2="$(env REQUIRED_COLUMNS=protocol EOI_PROTOCOL_DAY= COLUMN_LEVELS=mrd_level:1/2/3/4 COX_STUDY_TERM=none "${C}/bin/check_handoff_bundle.sh" "${W}/sgb" --no-sha --allow-missing-tools 2>&1)"
[[ $rc -ne 0 ]] && has "$out" "phenotypes.tsv lacks column 'study_group' (needed by COX_STUDY_TERM, the survival traits' study term (STUDY_GROUP_COL)" && ! has "$o2" "lacks column 'study_group'" \
    && ok "the bundle checker reads the same settings: the study term needs study_group; COX_STUDY_TERM=none does not" || bad "checker: rc=$rc $(grep -h study_group <<< "$out$o2" | head -2)"
# arm E: the reference is unadjusted for study in every trait; the adjusted arm adjusts EFS / OS through the study term
out="$(cd /tmp && env "${SITE[@]}" ARM=pooled_unadjusted "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" ARM=study_cohort TRAITS_LIST=os "$L" --dry-run 2>&1)"
[[ $rc -eq 0 ]] && grep -qP '^  COX_STUDY_TERM\tnone\tarm:pooled_unadjusted$' <<< "$out" && has "$out" "Study term: COX_STUDY_TERM=none: none: no study term" \
    && grep -qP '^  COX_STUDY_TERM\tstrata\tsettings$' <<< "$o2" && grep -qP '^  FACTOR_COVARIATES\tcyto_risk:favorable,study_group:@largest\tarm:study_cohort$' <<< "$o2" \
    && ok "arm E: pooled_unadjusted sets COX_STUDY_TERM=none (EFS / OS unadjusted for study too); study_cohort keeps the settings' strata for EFS / OS and study_group:@largest for the others" || bad "arm E: rc=$rc $(grep -P 'COX_STUDY|FACTOR_COV' <<< "$out$o2")"
out="$(cd /tmp && env "${SITE[@]}" SAMPLE_SUBSET=study_group=REDIAL RUN_LABEL=redial_only "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" SAMPLE_SUBSET=study_group=REDIAL,SJ_TXV RUN_LABEL=two_studies "$L" --dry-run 2>&1)"
[[ $rc -eq 0 ]] && has "$out" "Study term: SAMPLE_SUBSET=study_group=REDIAL keeps one study group, so the study term is a no-op in every analysis" && ! has "$out" "WARNING" && ! has "$o2" "no-op" \
    && ok "SAMPLE_SUBSET=study_group=REDIAL: the launch says the study term is a no-op there (one study group), refuses nothing; two study groups: no such note" || bad "one-study launch: rc=$rc $(grep -h 'Study term' <<< "$out$o2")"
rm -rf "${C:?}/results" "${C:?}/logs"
# STEP 2 for real (fake Slurm, the stub adapter writes the study tables of a survival task with a study term)
if [[ -n "${REAL_RSCRIPT}" ]] && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.grm.rds"; then
    rm -rf "${FAKE_SLURM_DIR:?}"/*
    out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" STRATA_LIST=EUR,AFR TRAITS_LIST=mrd,os FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"; rc=$?
    GD="${C}/results/gwas/os"; RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"; RD="${RD%/}"
    CL="$(cat "${C}"/logs/combine_os_*.out 2>/dev/null)"
    [[ $rc -eq 0 && "$(grep -c . "${GD}/study_groups.tsv" 2>/dev/null)" -eq 3 && "$(awk -F'\t' 'NR > 1 {print $1}' "${GD}/study_groups.tsv" | paste -sd, -)" == "EUR,AFR" ]] \
        && [[ "$(awk -F'\t' 'NR > 1 {print $1 ":" $4 ">" $5}' "${GD}/study_merges.tsv" | paste -sd, -)" == "EUR:REDIAL>SJ_TXV,AFR:REDIAL>SJ_TXV" ]] \
        && [[ "$(grep -vc '^##' "${GD}/study_term_sensitivity.tsv")" -eq 45 ]] && grep -qx '## strata=EUR,AFR' "${GD}/study_term_sensitivity.tsv" && grep -qx '## selection=stub' "${GD}/study_term_sensitivity.tsv" \
        && ! ls "${C}"/results/gwas/mrd/study_*.tsv >/dev/null 2>&1 && has "$CL" "Study term (COX_STUDY_TERM=strata): 2 merge(s) in 2 stratum(s)" \
        && grep -q 'QC GATE: passed (.*adapter_relatedness,adapter_study_term)' <<< "$CL" && grep -qP '^SURVIVAL_STUDY_TERM\tstrata: ' "${RD}/params.tsv" \
        && ok "STEP 2: per trait, every analysed stratum's study groups (chr1's), merges and lead SNPs under both forms (44 rows, 22 chromosomes x 2 strata) in gwas/os/study_groups.tsv, study_merges.tsv, study_term_sensitivity.tsv; none for mrd (a binary trait, declared in SB since 11 Dec 2026, D1); the gate requires adapter_study_term" \
        || bad "STEP 2 study tables: rc=$rc $(ls "${GD}" 2>&1 | paste -sd' ' -) $(tail -3 <<< "$CL")"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
else
    echo "  (real R or real .rds files in the stub bundle not available: the STEP 2 study-table check skipped)"
fi
# The adapter on toy Tractor files (survival; no GENESIS needed)
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/studyterm"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 160 60 AFR,EUR >/dev/null
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --mac_min 3 "$@" 2>&1); }
    out="$(ad --study_term strata --study_sensitivity_p 0.05 --output_prefix s/chr22)"; rc=$?
    H="$(zcat "${TD}/s/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^##')"
    [[ $rc -eq 0 ]] && grep -q '^## method=.*null: Cox proportional hazards (Breslow ties), no GRM, baseline stratified on the study group (study_group, 2 groups)$' <<< "$H" \
        && grep -qx '## study_term=strata (the main model, decided 1 Dec 2026): Cox stratified on study_group, a baseline hazard per study group and one SNP effect from all of them; sensitivity, for the lead SNPs (study_term_sensitivity.tsv): study_group as a factor covariate (reference: the largest group)' <<< "$H" \
        && grep -qx '## study_groups=COG (n=80, events=54); REDIAL (n=80, events=55); no merge at MIN_EVENTS_PER_STUDY=10' <<< "$H" && grep -qx '## covariates=sex,age_at_diagnosis' <<< "$H" \
        && has "$out" "QC PASS adapter_study_term (n=160) os / TOY / chr22: --study_term strata on study_group: COG (n=80, events=54); REDIAL (n=80, events=55)" \
        && grep -qx $'study_term\tstrata' "${TD}/s/chr22.run_counts.tsv" && grep -qx $'n_study_groups\t2' "${TD}/s/chr22.run_counts.tsv" \
        && grep -qP '^study_groups\tTOY\tos\t22\t160\t160\t0\tstudy_group \(--study_term strata\): COG \(n=80, events=54\)' "${TD}"/qc/accounting.d/*.tsv \
        && [[ "$(cat "${TD}/s/chr22.study_merges.tsv")" == $'STRATUM\tTRAIT\tstep\tmerged\tmerged_events\tmerged_period\tinto\tinto_events\tinto_period\toverlap_years\toverlap_share\tgap_years\trule\tnew_group\tnew_events\tnew_period' ]] \
        && ok "--study_term strata: the null stratified on the study group ('## method'), '## study_term=' (and the sensitivity form) and '## study_groups=' with events, adapter_study_term PASS, accounting row, run counts; no merge: a header-only study_merges.tsv" \
        || bad "strata: rc=$rc $(tail -3 <<< "$out") | $H"
    o1="$(ad --cox_strata study_group --output_prefix cs/chr22)"; o2="$(ad --study_term covariate --study_sensitivity_p 0.05 --output_prefix c/chr22)"; o3="$(ad --factor_covariates study_group:@largest --output_prefix f/chr22)"
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); r <- function(x) fread(file.path(commandArgs(TRUE)[1], x, "chr22.tractor_genesis.genomic_order.tsv.gz"))
            a <- r("s"); b <- r("cs"); c1 <- r("c"); f <- r("f"); k <- c("BETA_TOTAL", "SE_TOTAL", "P_TOTAL", "P_JOINT", "P_AFR", "P_EUR", "BETA_AFR", "P_JOINT_SCORE")
            s <- fread(file.path(commandArgs(TRUE)[1], "s", "chr22.study_term_sensitivity.tsv")); cs <- fread(file.path(commandArgs(TRUE)[1], "c", "chr22.study_term_sensitivity.tsv"))
            m <- c1[match(s$ID, c1$ID)]; m2 <- a[match(cs$ID, a$ID)]
            cat(isTRUE(all.equal(a[, ..k], b[, ..k], tolerance = 0)), isTRUE(all.equal(c1[, ..k], f[, ..k], tolerance = 0)),
                nrow(s) > 0 && identical(s$P_TOTAL_STUDY_COVARIATE, m$P_TOTAL) && identical(s$BETA_TOTAL_STUDY_COVARIATE, m$BETA_TOTAL) && identical(s$P_JOINT_STUDY_COVARIATE, m$P_JOINT),
                nrow(cs) > 0 && identical(cs$P_TOTAL_STUDY_STRATA, m2$P_TOTAL) && identical(cs$BETA_TOTAL_STUDY_STRATA, m2$BETA_TOTAL),
                all(pmin(s$P_TOTAL_STUDY_STRATA, s$P_JOINT_STUDY_STRATA) < 0.05), max(abs(a$P_TOTAL - c1$P_TOTAL), na.rm = TRUE) > 0, "\n")' "$TD" 2>&1)"
    [[ "$chk" == "TRUE TRUE TRUE TRUE TRUE TRUE " ]] && grep -qx '## covariates=sex,age_at_diagnosis,study_group_REDIAL' <<< "$(zcat "${TD}/c/chr22.tractor_genesis.genomic_order.tsv.gz")" \
        && ok "the strata form IS Cox stratified on the study group (identical to --cox_strata study_group), the covariate form IS study_group:@largest as a factor; each run's lead SNPs (P < 0.05 here) carry the other form's estimates, identical to that form's own run; the two forms differ" \
        || bad "forms: $chk $(grep -i 'error' <<< "$o1$o2$o3" | head -2)"
    # SP-3 (1 Dec 2026): the sensitivity form refits a lead SNP only through a testable test; the others are counted
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); d <- commandArgs(TRUE)[1]
            a <- fread(file.path(d, "c", "chr22.tractor_genesis.genomic_order.tsv.gz")); f <- file.path(d, "c", "chr22.study_term_sensitivity.tsv"); s <- fread(f)
            h <- grep("^## ", readLines(f), value = TRUE)
            b <- function(p) !is.na(p) & p < 0.05; t1 <- function(x) !is.na(x) & x == 1L
            below <- b(a$P_TOTAL) | b(a$P_JOINT); ok <- (b(a$P_TOTAL) & t1(a$TESTABLE_TOTAL)) | (b(a$P_JOINT) & t1(a$TESTABLE_JOINT))
            nx <- as.integer(sub("^## n_excluded_untestable=", "", grep("^## n_excluded_untestable=", h, value = TRUE)))
            cat(nrow(s) == sum(ok), identical(nx, sum(below & !ok)), setequal(s$ID, a$ID[ok]), "\n")' "$TD" 2>&1)"
    [[ "$chk" == "TRUE TRUE TRUE " ]] \
        && grep -qxF '## selection=P_TOTAL or P_JOINT < 0.05 in the main model (LEAD_SNP_P), through a testable test (TESTABLE_TOTAL / TESTABLE_JOINT = 1; SP-3, 1 Dec 2026)' "${TD}/c/chr22.study_term_sensitivity.tsv" \
        && ok "SP-3: the other form refits the lead SNPs that pass through a testable test only (P_TOTAL with TESTABLE_TOTAL 1, or P_JOINT with TESTABLE_JOINT 1); '## n_excluded_untestable=' counts the rest" || bad "sensitivity floor: $chk"
    # merges: four study groups, REDIAL with 2 events; the enrolment periods decide where it goes
    awk -F'\t' 'BEGIN {OFS = "\t"} NR == 1 {print; next} { i = NR - 1; g = (i <= 60) ? "COG_P9900" : (i <= 100) ? "COG_AALL0232_0331" : (i <= 140) ? "SJ_TXV" : "REDIAL"; $18 = g; if (g == "REDIAL" && i > 143) $8 = 0; print }' \
        "${TD}/toy.phenotypes.tsv" > "${TD}/m4.phenotypes.tsv"
    cp "${C}/config/sp_ok.tsv" "${TD}/periods.tsv"; sed -i 's/^COG_AALL0232_0331\t2002\t2006-06$/COG_AALL0232_0331\t2003\t2011/' "${TD}/periods.tsv"
    grep -v '^REDIAL' "${TD}/periods.tsv" > "${TD}/periods_noredial.tsv"
    o1="$(ad --phenotype m4.phenotypes.tsv --study_term strata --output_prefix m0/chr22)"; r1=$?
    o2="$(ad --phenotype m4.phenotypes.tsv --study_term strata --study_periods periods_noredial.tsv --output_prefix m1/chr22)"; r2=$?
    [[ $r1 -ne 0 && $r2 -ne 0 ]] && has "$o1" "QC FAIL adapter_study_term (n=160) os / TOY / chr22: study term (--study_term strata, study_group): the study groups need merging (MIN_EVENTS_PER_STUDY 10: REDIAL has 2 event(s)), and no enrolment periods were given: set STUDY_PERIODS" \
        && has "$o1" "The groups are never merged by another rule" && has "$o2" "periods_noredial.tsv (STUDY_PERIODS) has no row for REDIAL" \
        && grep -qx $'status\trefused_study_merge' "${TD}/m0/chr22.run_counts.tsv" && ! has "$o1$o2" "Fitting null model" && [[ ! -e "${TD}/m0/chr22.tractor_genesis.tsv.gz" ]] \
        && ok "a merge needed (REDIAL: 2 events) without the periods table, or without a row for REDIAL: the task stops before any fit, naming what is missing; adapter_study_term FAIL, status refused_study_merge" || bad "merge refusals: $r1/$r2 $(grep -h 'QC FAIL\|Error' <<< "$o1$o2" | head -3)"
    out="$(ad --phenotype m4.phenotypes.tsv --study_term strata --study_periods periods.tsv --study_sensitivity_p 0.05 --output_prefix m3/chr22)"; rc=$?
    H="$(zcat "${TD}/m3/chr22.tractor_genesis.genomic_order.tsv.gz" 2>/dev/null | grep '^##')"
    [[ $rc -eq 0 ]] && has "$out" "Study merge 1 (TOY / os): REDIAL (2 events, 2009 to 2014) into COG_AALL0232_0331 (30 events, 2003 to 2011): overlap 3 years, 0.25 of the combined span -> COG_AALL0232_0331+REDIAL, 32 events, 2003 to 2014" \
        && grep -qx '## study_groups=COG_P9900 (n=60, events=37); SJ_TXV (n=40, events=31); COG_AALL0232_0331+REDIAL (n=60, events=32); 1 merge at MIN_EVENTS_PER_STUDY=10 (STUDY_MERGE_OVERLAP=share; enrolment periods from periods.tsv; each merge in study_merges.tsv)' <<< "$H" \
        && grep -q '^## method=.*baseline stratified on the study group (study_group, 3 groups)$' <<< "$H" \
        && [[ "$(awk -F'\t' 'NR == 2 {print $1, $2, $4, $5, $7, $8, $10, $11, $12, $15}' "${TD}/m3/chr22.study_merges.tsv")" == "TOY os REDIAL 2 COG_AALL0232_0331 30 3 0.25 NA 32" ]] \
        && [[ "$(awk -F'\t' '$4 == "REDIAL" {print $9, $10, $11}' "${TD}/m3/chr22.study_groups.tsv")" == "COG_AALL0232_0331+REDIAL 60 32" ]] \
        && grep -q '^## study_groups=COG_P9900 (n=60, events=37); SJ_TXV' "${TD}/m3/chr22.study_term_sensitivity.tsv" \
        && ok "with the periods: REDIAL (2 events, 2009-2014) merged into COG_AALL0232_0331 (2003-2011: 3 years of overlap, 0.25 of the combined span 2003-2014; SJ_TXV ends 2007), logged (analysis, merged, into, overlap, events before and after) and in chr22.study_merges.tsv; the same 3 groups in both forms" \
        || bad "merge: rc=$rc $(grep -i 'study merge\|error' <<< "$out" | head -3) | $(grep study_groups <<< "$H")"
    out="$(ad --study_term strata --sample_subset study_group=REDIAL --output_prefix one/chr22)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "Study term: one study group among the analysed samples (REDIAL): the study term is a no-op here" \
        && grep -qx '## study_term=strata on study_group: a no-op here, one study group among the analysed samples (REDIAL): nothing to stratify on or adjust for, no sensitivity fit' <<< "$(zcat "${TD}/one/chr22.tractor_genesis.genomic_order.tsv.gz")" \
        && has "$out" "QC INFO adapter_study_term (n=80) os / TOY / chr22: --study_term strata on study_group (a no-op: one study group)" && [[ ! -e "${TD}/one/chr22.study_term_sensitivity.tsv" ]] \
        && ok "SAMPLE_SUBSET=study_group=REDIAL: one study group, the term a no-op, said in the log, the header and the verdict (INFO); no sensitivity fit; it does not fail" || bad "one group: rc=$rc $(tail -2 <<< "$out")"
    o1="$(ad --study_term strata --trait mrd --model binary --output_prefix x/chr22)"; r1=$?
    o2="$(ad --study_term strata --factor_covariates study_group:@largest --output_prefix x/chr22)"; r2=$?
    o3="$(ad --study_term strata --cox_strata study_group --output_prefix x/chr22)"; r3=$?
    o4="$(ad --output_prefix none/chr22)"; r4=$?
    [[ $r1 -ne 0 && $r2 -ne 0 && $r3 -ne 0 && $r4 -eq 0 ]] && has "$o1" "--study_term applies to --model survival only" && has "$o2" "--study_col study_group is also a covariate" \
        && has "$o3" "--cox_strata study_group is the study column" && has "$o4" "QC INFO adapter_study_term (n=160) os / TOY / chr22: survival, no study term (--study_term none)" \
        && grep -qx '## study_term=none: no study term (--study_term none: COX_STUDY_TERM=none, or not given)' <<< "$(zcat "${TD}/none/chr22.tractor_genesis.genomic_order.tsv.gz")" \
        && ok "refused up front: the study term on a binary trait, or its column also a factor covariate or --cox_strata; without --study_term (the Nextflow path, a run by hand): no study term, said ('## study_term=none'), INFO" || bad "adapter refusals: $r1/$r2/$r3/$r4"
    o1="$(ad --study_term strata --study_sensitivity_p 0.05 --null_model_rds cache/n.rds --output_prefix ca/chr22)"; o2="$(ad --study_term strata --study_sensitivity_p 0.05 --null_model_rds cache/n.rds --output_prefix cb/chr22)"
    o3="$(ad --study_term covariate --null_model_rds cache/n.rds --output_prefix cc/chr22)"
    has "$o2" "null loaded from cache/n.rds" && cmp -s "${TD}/ca/chr22.study_term_sensitivity.tsv" "${TD}/cb/chr22.study_term_sensitivity.tsv" && has "$o3" "refitting (differs in:" && grep -q 'study_term' <<< "$(grep refitting <<< "$o3")" \
        && ok "null cache: the second chromosome loads both forms' nulls (the same sensitivity table); another study term refits (the key names it)" || bad "cache: $(grep -h 'null' <<< "$o2$o3" | head -3)"
    head -101 "${TD}/toy.samples.txt" | tail -100 > "${TD}/keep100.txt"
    out="$(ad --study_term strata --sample_include keep100.txt --variant_include <(printf '22:101000:A:G\n22:102000:A:G\n') --output_prefix vi/chr22)"; rc=$?
    [[ $rc -eq 0 && "$(awk -F'\t' 'NR > 1 {s += $5} END {print s}' "${TD}/vi/chr22.study_groups.tsv")" == "$(awk -F'\t' '$1 == "n_null" {print $2}' "${TD}/vi/chr22.run_counts.tsv")" ]] \
        && [[ "$(grep -vc '^##' "${TD}/vi/chr22.study_term_sensitivity.tsv")" -eq 3 ]] && grep -q '^## selection=every variant of --variant_include' "${TD}/vi/chr22.study_term_sensitivity.tsv" \
        && ok "the study groups are counted on the samples the analysis fits (--sample_include: 100, the groups sum to n_null); with --variant_include every listed variant gets the sensitivity form, whatever its P" || bad "analysed samples: rc=$rc $(cat "${TD}/vi/chr22.study_groups.tsv" 2>&1)"
    # downstream: the pooled file and the lead-SNP comparison carry the study term
    for s in S1 S2; do zcat "${TD}/s/chr22.tractor_genesis.genomic_order.tsv.gz" | sed "s/^TOY\t/${s}\t/" | gzip > "${TD}/${s}.sumstats.gz"; done
    zcat "${TD}/m3/chr22.tractor_genesis.genomic_order.tsv.gz" | sed "s/^TOY\t/S2\t/" | gzip > "${TD}/S2.sumstats.gz"
    (cd "$TD" && "${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir . --strata S1,S2 --method fixed --output P.gz --threads 1 >/dev/null 2>&1)
    pm="$(zcat "${TD}/P.gz" 2>/dev/null | grep '^## study' | cut -d= -f1 | paste -sd' ' -)"
    zcat "${TD}/none/chr22.tractor_genesis.genomic_order.tsv.gz" > "${TD}/none.tsv"; zcat "${TD}/s/chr22.tractor_genesis.genomic_order.tsv.gz" > "${TD}/strata.tsv"
    out="$("${C}/bin/lead_snp_comparison.sh" --all --primary "${TD}/none.tsv" --comparison "${TD}/strata.tsv" --output "${TD}/cmp.tsv" 2>&1)"; rc=$?
    [[ "$pm" == "## study_term ## study_groups_S1 ## study_groups_S2" && $rc -eq 0 ]] && grep -q '^## primary_study_term=none: no study term' "${TD}/cmp.tsv" \
        && grep -q '^## comparison_study_term=strata (the main model' "${TD}/cmp.tsv" && grep -q '^## comparison_study_groups=COG (n=80, events=54); REDIAL' "${TD}/cmp.tsv" \
        && ok "the pooled file carries '## study_term=' (once: the strata agree) and '## study_groups_<S>=' (the groups differ); the lead-SNP comparison names each model's study term and groups" || bad "downstream: '$pm' rc=$rc $(grep '^## .*study' "${TD}/cmp.tsv")"
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: study-term adapter checks skipped)"
fi
rm -f "${C}"/config/sp_*.tsv

section "Adapter audit fixes (30 Nov 2026): null cache on values, hapcounts sum to 2, events and convergence recorded, KINSHIP, k = 1 reference"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/afix"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 40 AFR,EUR >/dev/null
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/t3" 120 40 AFR,AMR,EUR seed=4 >/dev/null
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 "$@" 2>&1); }
    # 1. the null cache: same values -> loaded (with its convergence verdict); changed event times -> refitted
    awk -F'\t' 'BEGIN {OFS = "\t"} NR >= 10 && NR <= 40 {$7 = $7 + 1.5} {print}' "${TD}/toy.phenotypes.tsv" > "${TD}/ev.phenotypes.tsv"
    o1="$(ad --null_model_rds cache/n.rds --output_prefix c/chr22)"; o2="$(ad --null_model_rds cache/n.rds --output_prefix c/chr21)"
    o3="$(ad --null_model_rds cache/n.rds --phenotype ev.phenotypes.tsv --output_prefix c/chr20)"
    has "$o1" "null saved to cache/n.rds" && has "$o2" "null loaded from cache/n.rds" && has "$o2" "QC PASS adapter_null_converged" \
        && has "$o3" "was fitted on other samples or settings: refitting (differs in: values_md5 )" && has "$o3" "null saved to cache/n.rds" \
        && ok "null cache: the same data loads it (convergence verdict filed again); 31 event times changed, same samples: refitted (differs in values_md5)" || bad "cache values: $(grep -h null <<< "$o2$o3")"
    "${REAL_RSCRIPT}" -e 'x <- readRDS(commandArgs(TRUE)[1]); x$key$cache_format <- NULL; x$fit_info <- NULL; saveRDS(x, commandArgs(TRUE)[1])' "${TD}/cache/n.rds"
    o4="$(ad --null_model_rds cache/n.rds --phenotype ev.phenotypes.tsv --output_prefix c/chr19)"
    has "$o4" "refitting (differs in: cache_format )" && ok "... a cache written by the adapter before the format version (no cache_format): refitted" || bad "cache format: $(grep null <<< "$o4")"
    grep -q 'null_key <- list(cache_format = NULL_CACHE_FORMAT, values_md5 = null_values_md5' "${C}/bin/tractor_genesis_adapter.R" && ok "the cache key carries the format version and the md5 of the values" || bad "cache key"
    # 2. hapcounts over the modelled ancestries sum to 2
    out="$(ad --tractor_prefix t3 --phenotype t3.phenotypes.tsv --ancestries AFR,EUR --output_prefix h3/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "Tractor hapcounts over the modelled ancestries (AFR,EUR) do not sum to 2 at 40 variant(s) of this chunk: 22:101000:A:G" \
        && has "$out" "--ancestries probably misses an ancestry the Tractor files carry" && has "$out" "QC FAIL adapter_hapcount_sum" && [[ ! -e "${TD}/h3/chr22.tractor_genesis.tsv.gz" ]] \
        && ok "AFR,AMR,EUR files run as --ancestries AFR,EUR: stops (exit $rc), naming the variants and the missing-ancestry hint; FAIL filed, no results" || bad "hapcount 3-way: rc=$rc $(tail -3 <<< "$out")"
    out="$(ad --tractor_prefix t3 --phenotype t3.phenotypes.tsv --ancestries AFR,AMR,EUR --output_prefix h3ok/chr22)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "QC PASS adapter_hapcount_sum (n=40) os / TOY / chr22: every sample's hapcounts over AFR,AMR,EUR sum to 2 at all 40 variants read" \
        && ok "... and with all three ancestries: PASS, every variant checked" || bad "hapcount ok: rc=$rc $(grep hapcount <<< "$out")"
    out="$(ad --ancestries AFR --ref_ancestry AFR --read_mode full --output_prefix h1/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "toy.hapcount.AFR.txt.gz (one ancestry: read to check it is 2 for every sample)" && has "$out" "do not sum to 2" \
        && ok "one label of a two-way layout run as k = 1 (--ancestries AFR, its hapcount file there): stops, --read_mode full too" || bad "k=1 subset: rc=$rc $(tail -2 <<< "$out")"
    # 3. events in the header and the counts; 0 events refused; the null's warnings and convergence recorded
    O="${TD}/c/chr22"; NE="$(awk -F'\t' 'NR > 1 && $8 == 1' "${TD}/toy.phenotypes.tsv" | wc -l)"
    grep -qx "## n_events=${NE}" <<< "$(zcat "${O}.tractor_genesis.genomic_order.tsv.gz" | grep '^##')" && grep -qx "n_events"$'\t'"${NE}" "${O}.run_counts.tsv" \
        && grep -qx $'null_converged\tTRUE' "${O}.run_counts.tsv" && grep -qx $'null_warnings\tnone' "${O}.run_counts.tsv" && grep -qx $'frailty_variance\tNA' "${O}.run_counts.tsv" \
        && has "$o1" "Events (os_event == 1) among the analysed samples: ${NE} of 120" \
        && ok "'## n_events=${NE}' above the table; n_events, null_converged, null_warnings, frailty_variance in the run counts" || bad "events: $(grep '^##' <<< "$(zcat "${O}.tractor_genesis.genomic_order.tsv.gz")") $(cat "${O}.run_counts.tsv")"
    awk -F'\t' 'BEGIN {OFS = "\t"} NR > 1 {$8 = 0} {print}' "${TD}/toy.phenotypes.tsv" > "${TD}/e0.phenotypes.tsv"
    out="$(ad --phenotype e0.phenotypes.tsv --output_prefix e0/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "0 events (os_event == 1) among the 120 analysed samples: a Cox null cannot be fitted" && grep -qx $'status\trefused_zero_events' "${TD}/e0/chr22.run_counts.tsv" \
        && grep -qx $'n_events\t0' "${TD}/e0/chr22.run_counts.tsv" && ! has "$out" "Fitting null model" \
        && ok "no event among the analysed samples: refused before any fit (exit $rc), named; status refused_zero_events, n_events 0" || bad "zero events: rc=$rc $(tail -2 <<< "$out")"
    awk -F'\t' 'BEGIN {OFS = "\t"} NR > 1 && $10 == 1 {$8 = 0} {print}' "${TD}/toy.phenotypes.tsv" > "${TD}/inf.phenotypes.tsv"
    out="$(ad --phenotype inf.phenotypes.tsv --output_prefix inf/chr22)"; rc=$?
    W1='Loglik converged before variable 1 ; coefficient may be infinite. [variable 1 = sex]'
    [[ $rc -eq 0 ]] && has "$out" "WARNING (null fit): ${W1}" && grep -qxF "## null_warnings=${W1}" <<< "$(zcat "${TD}/inf/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^##')" \
        && grep -qxF "null_warnings"$'\t'"${W1}" "${TD}/inf/chr22.run_counts.tsv" && has "$out" "QC PASS adapter_null_converged (n=120) os / TOY / chr22: Cox proportional hazards (Breslow ties), no GRM; converged (coxph: " \
        && has "$(cat "${TD}"/qc/assertions.d/adapter_null_converged.*)" "iteration(s) of at most 20); warnings: ${W1}" \
        && ok "no event in sex = 1: coxph's 'coefficient may be infinite' kept, naming the covariate (sex), in the log, '## null_warnings=', the counts and the verdict" || bad "inf coef: rc=$rc $(grep -i warn <<< "$out")"
    out="$("${REAL_RSCRIPT}" -e 'source(commandArgs(TRUE)[1]); cat(is.null(hapcount_sum_problem(list(variant_info = data.frame(ID = "v"), hapcount = list(A = matrix(c(1.0000001, NA), 1), B = matrix(c(1, 1), 1))), c("A", "B"))), "\n")' "${C}/bin/tractor_model.R" 2>&1)"
    [[ "$out" == "TRUE " ]] && ok "hapcount_sum_problem: a float hapcount within 1e-6 of 2 passes; a missing call (NA) is passed over" || bad "hapcount tolerance: $out"
    # 5. --kinship given but missing: stops (it used to fit without the GRM)
    out="$(ad --kinship nope.rds --output_prefix k0/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "--kinship nope.rds does not exist" && ! has "$out" "Fitting null model" && ok "--kinship naming a missing file: stops before any fit" || bad "kinship missing: rc=$rc $(tail -2 <<< "$out")"
    # 6. k = 1 without the reference: its own label; k = 2 without it: refused, naming the decision
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/afr" 120 20 AFR >/dev/null; rm -f "${TD}/afr.hapcount.AFR.txt.gz"
    out="$(ad --tractor_prefix afr --phenotype afr.phenotypes.tsv --ancestries AFR --ref_ancestry EUR --output_prefix k1/chr22)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "Note: --ref_ancestry EUR is not this stratum's ancestry; with one ancestry (AFR) there is no local-ancestry term, so AFR is the reference" \
        && has "$out" "QC INFO adapter_hapcount_sum" && ok "k = 1 (AFR) with --ref_ancestry EUR: runs, AFR the reference, said so" || bad "k=1 ref adapter: rc=$rc $(tail -2 <<< "$out")"
    out="$(ad --ref_ancestry AMR --output_prefix k2/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "the reference ancestry for strata without AMR is not decided" && ok "k = 2 (AFR,EUR) with --ref_ancestry AMR: refused, naming the open decision" || bad "k=2 ref adapter: rc=$rc"
    # 9. the coxme null: the GRM as given (it is 2 x kinship already), Breslow ties, the frailty variance recorded
    A="${C}/bin/tractor_genesis_adapter.R"
    ! grep -q 'as.matrix(kinship) \* 2' "$A" && grep -q 'coxme::coxme(f_me, data = surv_df, ties = "breslow",' "$A" \
        && grep -q 'null_method <- "Cox mixed model (coxme, frailty on the GRM as given (2 x kinship), Breslow ties)"' "$A" && grep -q 'frailty_variance = tau' "$A" \
        && grep -q 'grm     <- kin_mat \* 2' "${C}/bin/genesis_pcair_pcrelate.R" \
        && ok "coxme null: the GRM (already 2 x kinship) is no longer doubled; ties = breslow passed, as the label says; tau into the run counts" || bad "coxme label / ties"
    if ! "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("coxme", quietly = TRUE))' >/dev/null 2>&1; then
        echo "  SKIP coxme is not installed here: the coxme null (no doubling, Breslow ties, frailty variance) is checked by reading the code only"
    fi
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: adapter audit-fix checks skipped)"
fi

section "M-02: the Tractor matrices streamed chunk by chunk (default), the full read kept for comparison"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/m02"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/toy" 120 300 AFR,EUR >/dev/null
    ad() { (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix toy --phenotype toy.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum TOY --min_stratum_n 50 --chromosome 22 --chunk_size 64 "$@" 2>&1); }
    os="$(ad --read_mode stream --threads 2 --output_prefix s/chr22)"; of="$(ad --read_mode full --output_prefix f/chr22)"
    same="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1]); b <- fread(commandArgs(TRUE)[2]); cat(nrow(a), isTRUE(all.equal(a, b, tolerance = 0)), "\n")' \
            "${TD}/s/chr22.tractor_genesis.genomic_order.tsv.gz" "${TD}/f/chr22.tractor_genesis.genomic_order.tsv.gz" 2>&1)"
    [[ "$same" == "300 TRUE " ]] && has "$os" "read mode: stream" && has "$os" "Chunks: 5 | threads: 2" && has "$of" "Reading the Tractor files whole (--read_mode full)" \
        && ok "300 variants in chunks of 64: --read_mode stream (default, 2 threads) gives exactly the --read_mode full results" || bad "stream vs full: $same"
    has "$os" "Peak memory of this process:" && ok "the adapter reports its peak memory (VmHWM) at the end" || bad "peak memory line"
    zcat "${TD}/toy.dosage.EUR.txt.gz" | sed '101d' | gzip > "${TD}/d.tmp" && mv "${TD}/d.tmp" "${TD}/toy.dosage.EUR.txt.gz"
    out="$(ad --output_prefix x/chr22)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "Tractor files out of step in variants 65-128: toy.dosage.EUR.txt.gz (row 36: 22:201000:22:201000:A:G vs 22:200000:22:200000:A:G)" \
        && ok "a dose file missing a row: stops, naming the file and the first variant out of step (no silent misalignment)" || bad "out of step: rc=$rc $(tail -2 <<< "$out")"
else
    echo "  (real R with data.table, optparse, survival and Matrix not available: M-02 checks skipped)"
fi

section "CP-19: the total-dose 1-df test and EAF in every table; the MR-MEGA input; STEP 2b runs"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1 \
   && python3 -c 'import pandas' >/dev/null 2>&1; then
    TD="${W}/cp19"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/a" 120 100 AFR,EUR >/dev/null
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/e" 120 100 EUR id_prefix=T >/dev/null; rm -f "${TD}/e.hapcount.EUR.txt.gz"
    ad() { local pre=$1 anc=$2 st=$3; shift 3; (cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix "$pre" \
            --phenotype "${pre}.phenotypes.tsv" --trait os --model survival --time_col os_time --event_col os_event --ancestries "$anc" --ref_ancestry EUR \
            --covariates sex,age_at_diagnosis --stratum "$st" --min_stratum_n 50 --chromosome 22 --output_prefix "$st/chr22" "$@" 2>&1); }
    ad a AFR,EUR AAA >/dev/null; ad e EUR EUR >/dev/null
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1]); e <- fread(commandArgs(TRUE)[2])
            cat(all(c("EAF", "BETA_TOTAL", "SE_TOTAL", "P_TOTAL", "EAF_AFR", "EAF_EUR") %in% names(a)), sum(!is.na(a$BETA_TOTAL)),
                identical(e$BETA_TOTAL, e$BETA_EUR) && identical(e$SE_TOTAL, e$SE_EUR), "\n")' \
            "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" "${TD}/EUR/chr22.tractor_genesis.genomic_order.tsv.gz" 2>&1)"
    [[ "$chk" == "TRUE 100 TRUE " ]] && ok "toy sumstats carry EAF, BETA_TOTAL / SE_TOTAL / P_TOTAL and EAF_<anc>; EUR-only stratum: BETA_TOTAL identical to BETA_EUR" || bad "total columns: $chk"
    hd="$(zcat "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" | grep '^##' | cut -d= -f1 | paste -sd' ' -)"
    [[ "$hd" == "## stratum ## trait ## model ## n ## n_events ## method ## time_origin ## heterozygosity ## covariates ## assoc_model ## spa ## p_joint ## validity_floor ## relatedness ## study_term ## study_groups ## exact_refit" ]] && grep -q '^## method=.*null: Cox proportional hazards (Breslow ties), no GRM$' <<< "$(zcat "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" | head -8)" \
        && ok "'##' lines: stratum, trait, model, n, n_events, method (with the null actually fitted), time_origin, heterozygosity (1 Dec 2026), covariates, then (30 Nov 2026) assoc_model, spa, p_joint, validity_floor, then (1 Dec 2026) relatedness, study_term and study_groups, then (10 Dec 2026) exact_refit" || bad "header lines: $hd"
    zcat "${TD}/a.dosage.AFR.txt.gz" | awk -F'\t' 'NR > 1 {print $1 "\t" $3 "\t0\t" $2 "\t" $5 "\t" $4}' > "${TD}/a.bim"
    out="$(python3 -I "${C}/bin/sumstats_to_mrmega.py" --input "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" --output "${TD}/AAA.mrmega_in.tsv" --variants "${TD}/a.bim" 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "orientation: 100 of 100 rows checked against" && grep -qx '## beta_source=BETA_TOTAL' "${TD}/AAA.mrmega_in.tsv" \
        && [[ "$(grep -v '^##' "${TD}/AAA.mrmega_in.tsv" | head -1)" == $'MARKERNAME\tCHROMOSOME\tPOSITION\tEA\tNEA\tEAF\tN\tBETA\tSE' ]] \
        && [[ "$(grep -v '^##' "${TD}/AAA.mrmega_in.tsv" | awk -F'\t' 'NR > 1 && !($4 == "G" && $5 == "A")' | wc -l)" -eq 0 ]] \
        && ok "sumstats_to_mrmega.py: 100 rows, EA/NEA = ALT/REF on every row against the variant table; header names BETA_TOTAL as the source" || bad "converter: rc=$rc $out"
    # SP-4 (1 Dec 2026): MR-MEGA's SE is SE_P_TOTAL, the SE that agrees with the corrected P_TOTAL; the header says so
    chk="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- fread(commandArgs(TRUE)[1]); m <- fread(commandArgs(TRUE)[2], skip = "MARKERNAME")
            i <- match(m$MARKERNAME, a$ID); cat(nrow(m), all(abs(m$SE - a$SE_P_TOTAL[i]) < 1e-12 * pmax(1, abs(m$SE))), any(abs(m$SE - a$SE_TOTAL[i]) > 1e-9), "\n")' \
            "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" "${TD}/AAA.mrmega_in.tsv" 2>&1)"
    [[ "$chk" == "100 TRUE TRUE " ]] && grep -q '^## se_source=SE_P_TOTAL (the SE that agrees with the corrected P_TOTAL, |BETA| / qnorm(1 - P/2); SP-4)$' "${TD}/AAA.mrmega_in.tsv" \
        && ok "SP-4 sumstats_to_mrmega.py: SE = SE_P_TOTAL on every row (not the model SE_TOTAL, which the saddlepoint leaves unchanged), '## se_source=SE_P_TOTAL'" || bad "converter se_p: $chk"
    awk -F'\t' 'BEGIN {OFS = "\t"} {split($2, p, ":"); $2 = p[1] ":" p[2] ":" p[4] ":" p[3]; print}' "${TD}/a.bim" > "${TD}/swapped.bim"
    out="$(python3 -I "${C}/bin/sumstats_to_mrmega.py" --input "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" --output "${TD}/x.tsv" --variants "${TD}/swapped.bim" 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "ERROR: orientation: 100 row(s) do not match" && ok "... a variant table with ref and alt the other way round: refused" || bad "swapped: rc=$rc $out"
    # STEP 2b for real (fake Slurm, stub MR-MEGA): K=3 -> MR-MEGA with pc_axes 1; K=2 -> fixed effect
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"; mkdir -p "${C}/results/gwas/os" "${C}/logs"
    for s in AFR AMR EUR; do zcat "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" | gzip > "${C}/results/gwas/os/${s}.sumstats.gz"; done
    # AMR's copy: three testable variants made untestable (TESTABLE_TOTAL 0), for the flags file below (SP-3)
    zcat "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" | awk -F'\t' -v OFS='\t' '/^##/ {print; next} !h {h = 1; for (i = 1; i <= NF; i++) if ($i == "TESTABLE_TOTAL") c = i; print; next}
        $c == "1" && k < 3 {k++; $c = 0; print $4 > "/dev/stderr"} {print}' 2> "${TD}/amr_untestable.txt" | gzip > "${C}/results/gwas/os/AMR.sumstats.gz"
    mm() { (cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" LOG_DIR="${C}/logs" FAKE_SBATCH_RUN=1 sbatch --parsable --output="${C}/logs/mm_%j.out" slurm/submit_mrmega.sh os 2>&1 | head -1); }
    jid="$(mm)"; MO="${C}/results/mrmega/os/os.mrmega.result.tsv"
    [[ "$(grep '^##' "$MO" 2>/dev/null | paste -sd'|' -)" == "## method=MR-MEGA|## pc_axes=1|## K=3|## strata=AFR,AMR,EUR|## beta_source=BETA_TOTAL|## se_source=SE_P_TOTAL (the p-consistent SE, SP-4; each input header says)" ]] \
        && grep -q "MR-MEGA (stub) -i ${C}/results/mrmega/os/mrmega_inputs.in --pc 1 --qt -o ${C}/results/mrmega/os/os.mrmega" "${C}/logs/mm_${jid}.out" \
        && ! grep -q '^##' "${C}/results/mrmega/os/EUR.mrmega_in.plain.tsv" \
        && ok "K=3: MR-MEGA --pc 1 --qt on '##'-free copies; result with method / pc_axes / K / strata / beta_source / se_source lines" || bad "mrmega K=3: $(tail -3 "${C}/logs/mm_${jid}.out")"
    # SP-3: the validity flags beside the result, os.testable.tsv: per variant the strata whose estimate is untestable
    TT="${C}/results/mrmega/os/os.testable.tsv"
    NU="$(zcat "${TD}/AAA/chr22.tractor_genesis.genomic_order.tsv.gz" | awk -F'\t' '/^##/ {next} !h {h = 1; for (i = 1; i <= NF; i++) if ($i == "TESTABLE_TOTAL") c = i; next} $c == "0"' | wc -l)"
    [[ -s "$TT" && "$(grep -v '^##' "$TT" | head -1)" == $'MARKERNAME\tN_STRATA\tN_UNTESTABLE\tUNTESTABLE_STRATA\tTESTABLE' ]] && grep -qx '## model=survival' "$TT" \
        && [[ "$(grep -v '^##' "$TT" | awk -F'\t' 'NR > 1 && $2 == 3' | wc -l)" -eq 100 && "$(grep -v '^##' "$TT" | awk -F'\t' 'NR > 1 && $5 == 0 && $4 == "AFR,AMR,EUR"' | wc -l)" -eq "$NU" ]] \
        && [[ "$(grep -v '^##' "$TT" | awk -F'\t' 'NR > 1 && $3 == 1 && $4 == "AMR" && $5 == 0 {print $1}' | sort | paste -sd, -)" == "$(sort "${TD}/amr_untestable.txt" | paste -sd, -)" ]] \
        && grep -q "MR-MEGA os: validity flags of 100 variant(s), $((NU + 3)) with an untestable stratum" "${C}/logs/mm_${jid}.out" \
        && ok "SP-3 STEP 2b: os.testable.tsv beside the result ('## model=survival'; MARKERNAME, N_STRATA, N_UNTESTABLE, UNTESTABLE_STRATA, TESTABLE): the three variants untestable in AMR only flagged 0 naming AMR, the ${NU} untestable in every copy naming all three" || bad "testable file: NU=${NU} $(head -5 "$TT" 2>&1)"
    rm -f "${C}/results/gwas/os/AMR.sumstats.gz"
    jid="$(mm)"; FE="${C}/results/mrmega/os/os.fixed_effect.tsv"
    head -1 "$FE" 2>/dev/null | grep -qx '## pc_axes=0: fixed-effect meta-analysis, not MR-MEGA' && grep -qx '## strata=AFR,EUR' "$FE" \
        && ok "K=2: os.fixed_effect.tsv, its first line 'pc_axes=0: fixed-effect meta-analysis, not MR-MEGA'" || bad "mrmega K=2: $(tail -3 "${C}/logs/mm_${jid}.out")"
    rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
else
    echo "  (real R with data.table, optparse, survival and Matrix, or pandas, not available: CP-19 checks skipped)"
fi

section "CP-23: meta_analyze_strata.R: no single-stratum 'pooled' values, MAC over contributors, METHOD, sorted on the pooled P"
check "STEP 2 pools with --method fixed (decided 30 Nov 2026: IVW for the descriptive file; REML took ~80 h genome-wide)" grep -q -- '--method fixed' "${C}/slurm/submit_full_pipeline.sh"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/cp23"; rm -rf "${TD:?}"; mkdir -p "$TD"
    "${REAL_RSCRIPT}" -e '
        suppressPackageStartupMessages(library(data.table)); source(file.path(commandArgs(TRUE)[1], "sumstats_io.R")); set.seed(3)
        mk <- function(s, ids) { n <- length(ids); data.table(STRATUM = s, CHR = 1L, POS = 100L * seq_along(ids), ID = ids, REF = "A", ALT = "G", N = 100L,
            MAC_STRATUM = 50, EAF = 0.2, BETA_TOTAL = rnorm(n, 0.1, 0.05), SE_TOTAL = 0.1, P_TOTAL = runif(n), STAT_JOINT = 1, DF_JOINT = 2L, P_JOINT = runif(n),
            MAC_AFR = c(30, NA, rep(20, n - 2)), EAF_AFR = 0.2, BETA_AFR = c(0.2, NA, rnorm(n - 2, 0, 0.1)), SE_AFR = c(0.1, NA, rep(0.1, n - 2)), Z_AFR = 1, P_AFR = 0.3,
            MAC_EUR = 25, EAF_EUR = 0.2, BETA_EUR = rnorm(n, 0, 0.1), SE_EUR = 0.1, Z_EUR = 1, P_EUR = 0.3, Q_HET = 1, DF_HET = 1L, P_HET = 0.3, I2 = 0) }
        a <- mk("S1", c("v1", "v2", "v3", "solo")); b <- mk("S2", c("v1", "v2", "v3"))
        a[ID == "v3", `:=`(BETA_TOTAL = 0.9, SE_TOTAL = 0.05)]; b[ID == "v3", `:=`(BETA_TOTAL = 0.9, SE_TOTAL = 0.05)]
        d <- commandArgs(TRUE)[2]; fwrite_sumstats(a, file.path(d, "S1.sumstats.gz"), c(covariates = "sex")); fwrite_sumstats(b, file.path(d, "S2.sumstats.gz"), c(covariates = "sex"))
        b[, STRATUM := "S9"]; fwrite_sumstats(b, file.path(d, "S3.sumstats.gz"), c(covariates = "sex"))' "${C}/bin" "$TD"
    "${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir "$TD" --strata S1,S2 --method fixed --output "${TD}/P.gz" --threads 1 >/dev/null 2>&1
    out="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); p <- fread(commandArgs(TRUE)[1])
        solo <- p[ID == "solo"]; cat(solo$N_STRATA, is.na(solo$BETA_TOTAL) && is.na(solo$P_TOTAL) && is.na(solo$BETA_AFR) && is.na(solo$BETA_EUR), "|",
        p[ID == "v1"]$MAC_AFR, p[ID == "v2"]$MAC_AFR, p[ID == "v3"]$MAC_AFR, "|", p$ID[1], p$P_TOTAL[1] == min(p$P_TOTAL, na.rm = TRUE), "|",
        unique(p[N_STRATA == 2]$METHOD), "|", all(c("Q_HET_NAIVE", "P_HET_NAIVE", "I2_NAIVE") %in% names(p)), any(c("Q_HET", "P_HET", "I2") %in% names(p)), "\n")' "${TD}/P.gz" 2>&1)"
    [[ "$out" == "1 TRUE | 60 NA 40 | v3 TRUE | IVW | TRUE FALSE " ]] && grep -qx '## sorted_on=P_TOTAL (pooled total-dose effect)' <<< "$(zcat "${TD}/P.gz" | sed -n 1,6p)" \
        && ok "a variant in one stratum: N_STRATA 1, every pooled value NA; MAC over contributing strata (60, NA, 40); METHOD set; top row the smallest P_TOTAL; heterogeneity *_NAIVE" || bad "meta CP-23: $out"
    v3="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); p <- fread(commandArgs(TRUE)[1])[ID == "v3"]
        cat(sprintf("%.10f %.10f %.6f %s", p$BETA_TOTAL, p$SE_TOTAL, p$I2_STRATA_TOTAL, p$METHOD))' "${TD}/P.gz" 2>&1)"
    [[ "$v3" == "0.9000000000 0.0353553391 0.000000 IVW" ]] \
        && ok "fixed effect on whole columns (30 Nov 2026): v3 at 0.9 / SE 0.05 in both strata pools to 0.9, SE 0.05/sqrt(2), I2 0, METHOD IVW" \
        || bad "IVW arithmetic: $v3"
    out="$("${REAL_RSCRIPT}" "${C}/bin/meta_analyze_strata.R" --input_dir "$TD" --strata S1,S3 --method fixed --output "${TD}/Q.gz" --threads 1 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "is pooled as stratum S3 but its STRATUM column says S9" && ok "the input's STRATUM column is kept and checked, not re-derived" || bad "STRATUM check: rc=$rc"
fi

section "CP-16 (extraction): FLARE -> Tractor files, labelled through the index map, checked"
TD="${W}/cp16a"; rm -rf "${TD:?}"; mkdir -p "${TD}/handoff/local_ancestry/flare"
python3 -I "${C}/tests/toy/make_toy_flare.py" "${TD}/handoff/local_ancestry/flare/chr22.anc.vcf.gz" 120 80 EUR,AFR,AMR chr22 3 >/dev/null
printf 'anc_index\tlabel\n0\tEUR\n1\tAFR\n2\tAMR\n' > "${TD}/handoff/local_ancestry/flare_index_map.tsv"
printf '# run_id\tcp16a\npath\tsha256\tbytes\trole\n' > "${TD}/handoff/manifest.tsv"   # no '# lai_method': flare
X="${C}/tests/toy/fake_extract_tracts_flare.py"
out="$(bash "${C}/bin/la_flare_to_tractor.sh" "${TD}/handoff/local_ancestry/flare/chr22.anc.vcf.gz" "${TD}/handoff/local_ancestry/flare_index_map.tsv" "${TD}/out/chr22" "$X" 2>&1)"; rc=$?
n=0; for lab in AFR AMR EUR; do for kind in hapcount dosage; do [[ -s "${TD}/out/chr22.${kind}.${lab}.txt.gz" ]] && n=$((n + 1)); done; done
[[ $rc -eq 0 && $n -eq 6 ]] && has "$out" "hapcounts sum to 2, 0 <= dosage <= hapcount everywhere; first 80 records agree with" && has "$out" "the index map matches its ##ANCESTRY line" \
    && [[ "$(zcat "${TD}/out/chr22.hapcount.EUR.txt.gz" | head -1 | cut -f1-6)" == $'CHROM\tPOS\tID\tREF\tALT\tS0001' ]] \
    && ok "chr22: a hapcount AND a dosage file for each of AFR, AMR, EUR (CHROM POS ID REF ALT then IIDs); sums 2, dosage <= hapcount, records agree with GT + AN1/AN2" || bad "extraction: rc=$rc n=$n $(tail -2 <<< "$out")"
printf 'anc_index\tlabel\n0\tAFR\n1\tEUR\n2\tAMR\n' > "${TD}/alphabetical_map.tsv"
out="$(bash "${C}/bin/la_flare_to_tractor.sh" "${TD}/handoff/local_ancestry/flare/chr22.anc.vcf.gz" "${TD}/alphabetical_map.tsv" "${TD}/bad/chr22" "$X" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "but the FLARE VCF's own ##ANCESTRY line says" && ok "an index map in another order than FLARE's own (e.g. alphabetical): refused" || bad "map order: rc=$rc"
out="$(FAKE_EXTRACT_DOSAGE_ONLY=1 bash "${C}/bin/la_flare_to_tractor.sh" "${TD}/handoff/local_ancestry/flare/chr22.anc.vcf.gz" "${TD}/handoff/local_ancestry/flare_index_map.tsv" "${TD}/d/chr22" "$X" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "the extraction wrote no hapcount file for ancestry index 0 (EUR)" && ok "an extraction that writes dosage files only: refused (the regression needs both)" || bad "dosage only: rc=$rc"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/ph" 120 20 EUR id_prefix=S >/dev/null    # its phenotype file (IDs S0001..)
    out="$(cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix out/chr22 --phenotype ph.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,AMR,EUR --ref_ancestry EUR \
            --covariates sex --stratum ALL --min_stratum_n 50 --chromosome 22 --mac_min 1 --output_prefix res/chr22 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && [[ "$(grep -c '(named by label)' <<< "$out")" -eq 3 ]] && ok "the adapter reads them by label, no naming fallback (3 ancestries)" || bad "adapter on extraction: rc=$rc $(grep -i 'named\|error' <<< "$out" | head -3)"
fi
mkdir -p "${C}/logs"
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" HANDOFF_DIR="${TD}/handoff" FAKE_SBATCH_RUN=1 sbatch --parsable --array=22 --output="${C}/logs/lae_%A_%a.out" slurm/submit_la_extract.sh 2>&1)"
jid="$(head -1 <<< "$out")"
grep -q "Completed chr22" "${C}/logs/lae_${jid}_22.out" 2>/dev/null && [[ -s "${C}/data/tractor/cohort/chr22.dosage.AMR.txt.gz" ]] && grep -q "activated lai\|lai" "${C}/logs/lae_${jid}_22.out" \
    && ok "slurm/submit_la_extract.sh: chromosome 22's task, in the lai env, writes data/tractor/cohort/chr22.*" || bad "la_extract array: $(tail -3 "${C}/logs/lae_${jid}_22.out" 2>&1)"
grep -q "Local ancestry: lai_method flare (the bundle's manifest)" "${C}/logs/lae_${jid}_22.out" \
    && ok "a manifest without '# lai_method' (made before 9 Dec 2026) is read as flare" || bad "lai_method absent: $(grep -i 'lai_method' "${C}/logs/lae_${jid}_22.out")"
out="$(bash "${C}/bin/la_flare_to_tractor.sh" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "usage: la_flare_to_tractor.sh" && ok "bin/la_flare_to_tractor.sh (the old name) still works, as the flare form of bin/la_to_tractor.sh" || bad "old name: rc=$rc $out"
rm -rf "${C:?}/data/tractor/cohort" "${C:?}/logs" "${C:?}/results"

section "CP-16 (extraction, RFMix v2, the default since 9 Dec 2026): phased GT + msp -> Tractor files, labelled by the msp's own codes"
# Codes in a non-alphabetical order (EUR=0 AFR=1 AMR=2), so a label taken from position or alphabet would show.
# The toy VCF has GT and DS only: no FORMAT/HDS (as an All of Us return), which the extraction never reads.
TD="${W}/cp16r"; rm -rf "${TD:?}"; mkdir -p "${TD}/handoff/local_ancestry/rfmix2" "${TD}/handoff/genotypes"
RV="${TD}/handoff/genotypes/chr22.phased.dose.vcf.gz"; RM="${TD}/handoff/local_ancestry/rfmix2/chr22.msp.tsv"
python3 -I "${C}/tests/toy/make_toy_rfmix2.py" "$RV" "$RM" 120 95 EUR,AFR,AMR chr22 3 >/dev/null
printf '# run_id\tcp16r\n# lai_method\trfmix2\npath\tsha256\tbytes\trole\n' > "${TD}/handoff/manifest.tsv"
XR="${C}/tests/toy/fake_extract_tracts.py"
out="$(python3 "${C}/bin/la_rfmix2_msp.py" codes "$RM" 2>&1)"
[[ "$out" == $'anc_index\tlabel\n0\tEUR\n1\tAFR\n2\tAMR' ]] && ok "la_rfmix2_msp.py codes: the index map from the msp's line 1 (EUR=0 AFR=1 AMR=2), not alphabetical" || bad "codes: $out"
out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "$RV" "$RM" "${TD}/out/chr22" --extractor "$XR" 2>&1)"; rc=$?
n=0; for lab in AFR AMR EUR; do for kind in hapcount dosage; do [[ -s "${TD}/out/chr22.${kind}.${lab}.txt.gz" ]] && n=$((n + 1)); done; done
[[ $rc -eq 0 && $n -eq 6 ]] && has "$out" "120 samples = the VCF's, in its order" && has "$out" "hapcounts sum to 2, 0 <= dosage <= hapcount everywhere; first 86 records agree with" \
    && has "$out" "codes -> labels from the msp's line 1" && has "$out" "anc0 hapcount -> chr22.hapcount.EUR.txt.gz" \
    && [[ "$(zcat "${TD}/out/chr22.dosage.AFR.txt.gz" | head -1 | cut -f1-6)" == $'CHROM\tPOS\tID\tREF\tALT\tS0001' ]] \
    && has "$out" "Tractor files: 86 of 95 VCF records written; 9 dropped (outside RFMix's msp windows: 0 before the first window, 9 between windows), 1 past the last window kept with its calls" \
    && ok "chr22 (95 sites, 10 windows): hapcount AND dosage for AFR, AMR, EUR; 86 rows (Tractor skips each inner window's last site, and says how many); every row checked against GT + the msp" || bad "rfmix2 extraction: rc=$rc n=$n $(tail -3 <<< "$out")"
if [[ -n "${TRACTOR_SCRIPTS_DIR:-}" && -f "${TRACTOR_SCRIPTS_DIR}/extract_tracts.py" ]]; then
    out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "$RV" "$RM" "${TD}/real/chr22" --extractor "${TRACTOR_SCRIPTS_DIR}/extract_tracts.py" 2>&1)"; rc=$?
    same=1; for lab in AFR AMR EUR; do for kind in hapcount dosage; do cmp -s <(zcat "${TD}/out/chr22.${kind}.${lab}.txt.gz") <(zcat "${TD}/real/chr22.${kind}.${lab}.txt.gz") || same=0; done; done
    [[ $rc -eq 0 && $same -eq 1 ]] && ok "Tractor's own extract_tracts.py (TRACTOR_SCRIPTS_DIR): passes the same check and writes byte-identical files to the stand-in" || bad "real Tractor: rc=$rc same=$same $(tail -2 <<< "$out")"
else
    echo "  skip Tractor's own extract_tracts.py against the stand-in: set TRACTOR_SCRIPTS_DIR to a Tractor checkout's scripts/ to run it"
fi
# an imputed dosage VCF is denser than the SNPs RFMix ran on: sites before the first window and between windows are
# not written by Tractor, and the wrapper must say how many (1 before + 9 epos SNPs + 9 sites just after them = 19 of 191)
python3 -I "${C}/tests/toy/make_toy_rfmix2.py" "${TD}/dense.vcf.gz" "${TD}/dense.msp.tsv" 120 95 EUR,AFR,AMR chr22 3 dense=1 >/dev/null
DROP_LINE="Tractor files: 172 of 191 VCF records written; 19 dropped (outside RFMix's msp windows: 1 before the first window, 18 between windows), 2 past the last window kept with its calls"
out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "${TD}/dense.vcf.gz" "${TD}/dense.msp.tsv" "${TD}/dn/chr22" --extractor "$XR" 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "$DROP_LINE" && ! has "$out" "WARNING" \
    && ok "a dosage VCF denser than the msp (191 records, 95 RFMix SNPs): the 19 records Tractor does not write are counted and placed (1 before the first window, 18 between windows)" || bad "dense rfmix2: rc=$rc $(tail -3 <<< "$out")"
if [[ -n "${TRACTOR_SCRIPTS_DIR:-}" && -f "${TRACTOR_SCRIPTS_DIR}/extract_tracts.py" ]]; then
    out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "${TD}/dense.vcf.gz" "${TD}/dense.msp.tsv" "${TD}/dnr/chr22" --extractor "${TRACTOR_SCRIPTS_DIR}/extract_tracts.py" 2>&1)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "$DROP_LINE" && ! has "$out" "WARNING" \
        && ok "the same dense VCF through Tractor's own extract_tracts.py: the same 19 records dropped, counted the same way" || bad "dense real Tractor: rc=$rc $(tail -3 <<< "$out")"
fi
# what Tractor would get silently wrong is refused before it runs
awk 'BEGIN { FS = OFS = "\t" } NR == 2 { t = $7; $7 = $9; $9 = t; t = $8; $8 = $10; $10 = t } { print }' "$RM" > "${TD}/swapped.msp.tsv"
out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "$RV" "${TD}/swapped.msp.tsv" "${TD}/sw/chr22" --extractor "$XR" 2>&1)"; rc=$?
[[ $rc -ne 0 && ! -e "${TD}/sw/chr22.hapcount.EUR.txt.gz" ]] && has "$out" "have the same samples in a different order (first difference at sample 1: msp S0002, VCF S0001)" \
    && ok "msp samples in another order than the VCF's: refused before extraction (Tractor pairs them by position)" || bad "sample order: rc=$rc $(tail -2 <<< "$out")"
sed '3,$s/^chr22\t/22\t/' "$RM" > "${TD}/contig.msp.tsv"
out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "$RV" "${TD}/contig.msp.tsv" "${TD}/ct/chr22" --extractor "$XR" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "spells the contig '22' and" && has "$out" "'chr22'" && ok "msp contig '22' against VCF 'chr22': refused (Tractor would give every site the last window's calls)" || bad "contig: rc=$rc $(tail -2 <<< "$out")"
zcat "$RV" | awk 'BEGIN { FS = OFS = "\t" } !/^#/ { for (i = 10; i <= NF; i++) sub(/\|/, "/", $i) } { print }' | gzip -c > "${TD}/unphased.vcf.gz"
out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "${TD}/unphased.vcf.gz" "$RM" "${TD}/up/chr22" --extractor "$XR" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "not phased (a|b); Tractor needs phased genotypes" && ok "an unphased VCF: refused" || bad "unphased: rc=$rc $(tail -2 <<< "$out")"
sed '1s/.*/#Subpopulation order\/codes: EUR=0\tAFR=2/' "$RM" > "${TD}/gap.msp.tsv"
out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "$RV" "${TD}/gap.msp.tsv" "${TD}/gp/chr22" --extractor "$XR" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "line 1 codes are [0, 2], not 0..1" && ok "an msp code line that is not 0..K-1: refused" || bad "code gap: rc=$rc $(tail -2 <<< "$out")"
out="$(FAKE_EXTRACT_DOSAGE_ONLY=1 bash "${C}/bin/la_to_tractor.sh" rfmix2 "$RV" "$RM" "${TD}/d/chr22" --extractor "$XR" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "the extraction wrote no hapcount file for ancestry index 0 (EUR)" && ok "an extraction that writes dosage files only: refused" || bad "rfmix2 dosage only: rc=$rc"
# the check itself catches files that do not follow the msp (here: AFR and AMR swapped after extraction)
mkdir -p "${TD}/mix"; for kind in hapcount dosage; do cp "${TD}/out/chr22.${kind}.EUR.txt.gz" "${TD}/mix/chr22.${kind}.EUR.txt.gz"
    cp "${TD}/out/chr22.${kind}.AFR.txt.gz" "${TD}/mix/chr22.${kind}.AMR.txt.gz"; cp "${TD}/out/chr22.${kind}.AMR.txt.gz" "${TD}/mix/chr22.${kind}.AFR.txt.gz"; done
out="$(python3 "${C}/bin/la_tractor_check.py" --prefix "${TD}/mix/chr22" --labels EUR,AFR,AMR --vcf "$RV" --msp "$RM" 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "hapcount / dosage differ from GT + the msp window's calls" && ok "la_tractor_check.py --msp: files labelled against the msp's codes are refused" || bad "check --msp: rc=$rc $out"
if [[ -n "${REAL_BCFTOOLS}" ]]; then
    # the maf01 site restriction: every other position, the .bim spelling the chromosome 22 (the VCF chr22)
    zcat "$RV" | awk '!/^#/ { n++; if (n % 2) print "22\tchr22:" $2 ":A:G\t0\t" $2 "\tG\tA" }' > "${TD}/maf01.bim"
    nb=$(wc -l < "${TD}/maf01.bim")
    out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "$RV" "$RM" "${TD}/st/chr22" --sites "${TD}/maf01.bim" --extractor "$XR" 2>&1)"; rc=$?
    nr=$(( $(zcat "${TD}/st/chr22.hapcount.EUR.txt.gz" | wc -l) - 1 ))
    off=$(zcat "${TD}/st/chr22.hapcount.EUR.txt.gz" | awk 'NR > 1 {print $2}' | { grep -cvxFf <(cut -f4 "${TD}/maf01.bim") || true; })
    [[ $rc -eq 0 && $nr -gt 0 && $nr -le $nb && $off -eq 0 ]] && has "$out" "Restricted ${RV} to the ${nb} chr22 positions of ${TD}/maf01.bim" \
        && ok "--sites (the bundle's maf01 .bim, chromosome spelt 22): only its positions are extracted (${nr} rows of ${nb} sites), and checked" || bad "--sites: rc=$rc nr=$nr nb=$nb off-list=$off $(tail -2 <<< "$out")"
    awk 'BEGIN { OFS = "\t" } { $1 = "21"; print }' "${TD}/maf01.bim" > "${TD}/chr21.bim"
    out="$(bash "${C}/bin/la_to_tractor.sh" rfmix2 "$RV" "$RM" "${TD}/s21/chr22" --sites "${TD}/chr21.bim" --extractor "$XR" 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "has no site on chr22" && ok "--sites with no site on this chromosome: refused, not an empty extraction" || bad "--sites none: rc=$rc"
    # the Slurm task reads the bundle's manifest (lai_method rfmix2) and runs in the lai env
    cp "${TD}/maf01.bim" "${TD}/handoff/genotypes/cohort.hardcall.maf01.bim"
    mkdir -p "${C}/logs"
    out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" HANDOFF_DIR="${TD}/handoff" FAKE_SBATCH_RUN=1 sbatch --parsable --array=22 --output="${C}/logs/lar_%A_%a.out" slurm/submit_la_extract.sh 2>&1)"
    jid="$(head -1 <<< "$out")"
    grep -q "Completed chr22" "${C}/logs/lar_${jid}_22.out" && grep -q "Local ancestry: lai_method rfmix2 (the bundle's manifest)" "${C}/logs/lar_${jid}_22.out" \
        && grep -q "first [0-9]* records agree with .* GT + .*chr22.msp.tsv windows" "${C}/logs/lar_${jid}_22.out" && [[ -s "${C}/data/tractor/cohort/chr22.dosage.AMR.txt.gz" ]] \
        && ok "slurm/submit_la_extract.sh with '# lai_method rfmix2': the phased dosage VCF restricted to the maf01 .bim, the msp, extract_tracts.py, in the lai env" || bad "la_extract rfmix2: $(tail -4 "${C}/logs/lar_${jid}_22.out" 2>&1)"
    out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" HANDOFF_DIR="${TD}/handoff" DRY_RUN=1 bash slurm/submit_la_extract.sh 2>&1)"
    has "$out" "la_to_tractor.sh rfmix2 ${TD}/handoff/genotypes/chr1.phased.dose.vcf.gz ${TD}/handoff/local_ancestry/rfmix2/chr1.msp.tsv" && has "$out" "--sites ${TD}/handoff/genotypes/cohort.hardcall.maf01.bim" \
        && ok "DRY_RUN=1: the rfmix2 command for chromosome 1" || bad "dry run rfmix2: $out"
    rm -rf "${C:?}/data/tractor/cohort" "${C:?}/logs"
else
    echo "  skip --sites and the Slurm task with lai_method rfmix2: no real bcftools on this machine (the lai env carries one)"
fi
sed -i 's/^# lai_method\trfmix2$/# lai_method\trfmix/' "${TD}/handoff/manifest.tsv"
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" HANDOFF_DIR="${TD}/handoff" DRY_RUN=1 bash slurm/submit_la_extract.sh 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "'# lai_method' is 'rfmix', not rfmix2 or flare" && ok "a manifest naming another method: the task refuses, naming the value" || bad "bad lai_method: rc=$rc $out"
# bin/slurm_utils.sh bundle_lai_method reads the manifest as bin/check_handoff_bundle.sh does: '# local_ancestry' (the
# harmonization branch's interim key) when '# lai_method' is absent, rfmix2 whenever named; no key at all on a bundle
# with local_ancestry/rfmix2/ is refused, naming the line to add
lm() { printf '# run_id\tcp16r\n%bpath\tsha256\tbytes\trole\n' "$1" > "${TD}/handoff/manifest.tsv"
       (HANDOFF_DIR="${TD}/handoff"; source "${C}/bin/slurm_utils.sh"; bundle_lai_method) 2>&1; }
o1="$(lm '# local_ancestry\trfmix2,flare\n')"; o2="$(lm '# local_ancestry\tflare\n')"; o3="$(lm '')"
o4="$(lm '# lai_method\tflare\n# local_ancestry\trfmix2\n')"
[[ "$o1" == rfmix2 && "$o2" == flare ]] && has "$o3" "has no '# lai_method' line, so the bundle would be read as a FLARE bundle" && has "$o3" "local_ancestry/rfmix2/ exists" \
    && has "$o4" "'# lai_method flare' disagrees with '# local_ancestry rfmix2'" \
    && ok "bundle_lai_method: '# local_ancestry rfmix2,flare' -> rfmix2, 'flare' -> flare; no key with local_ancestry/rfmix2/ present, or two keys that disagree: refused" || bad "bundle_lai_method keys: [$o1] [$o2] [$o3] [$o4]"
rm -f "${TD}/handoff/manifest.tsv"
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" HANDOFF_DIR="${TD}/handoff" DRY_RUN=1 bash slurm/submit_la_extract.sh 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "manifest.tsv (the bundle's manifest, which says its lai_method) is missing or empty" && ok "no manifest: the task refuses rather than guess the method" || bad "no manifest: rc=$rc $out"

section "CP-16 (layout, RFMix v2): labels from the msp's code line; the GENESIS adapter runs on them without HDS"
TD="${W}/cp16s"; rm -rf "${TD:?}"; mkdir -p "${TD}/handoff/local_ancestry/rfmix2" "${TD}/handoff/genotypes" "${C}/results/strata" "${C}/logs"
printf 'S%04d\n' $(seq 1 60) > "${TD}/all.txt"; head -40 "${TD}/all.txt" > "${C}/results/strata/ADM.samples.txt"; tail -20 "${TD}/all.txt" > "${C}/results/strata/EUO.samples.txt"
python3 -I "${C}/tests/toy/make_toy_rfmix2.py" "${TD}/handoff/genotypes/chr22.phased.dose.vcf.gz" "${TD}/handoff/local_ancestry/rfmix2/chr22.msp.tsv" "${TD}/all.txt" 60 EUR,AFR chr22 5 "pure=$(paste -sd, "${C}/results/strata/EUO.samples.txt")" >/dev/null
printf '# run_id\tcp16s\n# lai_method\trfmix2\npath\tsha256\tbytes\trole\n' > "${TD}/handoff/manifest.tsv"
bash "${C}/bin/la_to_tractor.sh" rfmix2 "${TD}/handoff/genotypes/chr22.phased.dose.vcf.gz" "${TD}/handoff/local_ancestry/rfmix2/chr22.msp.tsv" "${C}/data/tractor/cohort/chr22" --extractor "${C}/tests/toy/fake_extract_tracts.py" >/dev/null 2>&1
lay() { (cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" HANDOFF_DIR="${TD}/handoff" STRATA_LIST=ADM,EUO FAKE_SBATCH_RUN=1 sbatch --parsable "$@" 2>&1 | head -1); }
jid="$(lay --output="${C}/logs/lrs_%j.out" slurm/submit_tractor_layout.sh ancestries)"
[[ "$(paste -sd, "${C}/data/tractor/ADM/ancestries.txt" 2>/dev/null)" == "AFR,EUR" && "$(paste -sd, "${C}/data/tractor/EUO/ancestries.txt" 2>/dev/null)" == "EUR" ]] \
    && grep -q "Stratum EUO: haplotype shares EUR=1.000000 AFR=0.000000 -> EUR" "${C}/logs/lrs_${jid}.out" \
    && ok "ancestries with lai_method rfmix2: labels EUR,AFR from the msp's codes; ADM gets AFR,EUR, the EUR-only stratum EUR" || bad "rfmix2 ancestries: $(tail -3 "${C}/logs/lrs_${jid}.out" 2>&1)"
jid="$(lay --array=21 --output="${C}/logs/lrl_%A_%a.out" slurm/submit_tractor_layout.sh split)"
[[ -s "${C}/data/tractor/ADM/chr22.hapcount.AFR.txt.gz" && -s "${C}/data/tractor/ADM/chr22.dosage.EUR.txt.gz" ]] && ok "split with lai_method rfmix2: ADM's chr22 hapcount + dosage files" || bad "rfmix2 split: $(tail -3 "${C}/logs/lrl_${jid}_21.out" 2>&1)"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TD}/ph" 60 20 EUR id_prefix=S >/dev/null
    out="$(cd "$TD" && GWAS_QC_DIR="${TD}/qc" "${REAL_RSCRIPT}" "${C}/bin/tractor_genesis_adapter.R" --tractor_prefix "${C}/data/tractor/cohort/chr22" --phenotype ph.phenotypes.tsv \
            --trait os --model survival --time_col os_time --event_col os_event --ancestries AFR,EUR --ref_ancestry EUR \
            --covariates sex --stratum ALL --min_stratum_n 20 --chromosome 22 --mac_min 1 --output_prefix res/chr22 2>&1)"; rc=$?
    hds="$(zcat "${TD}/handoff/genotypes/chr22.phased.dose.vcf.gz" | grep -c 'ID=HDS')"
    [[ $rc -eq 0 && "$hds" -eq 0 ]] && [[ "$(grep -c '(named by label)' <<< "$out")" -eq 2 ]] \
        && ok "the Tractor-GENESIS adapter runs on RFMix v2 files made from a VCF with no FORMAT/HDS (phased GT + local ancestry only)" || bad "adapter on rfmix2: rc=$rc hds=$hds $(grep -i 'named\|error' <<< "$out" | head -3)"
fi
rm -rf "${C:?}/data/tractor/cohort" "${C:?}/data/tractor/ADM" "${C:?}/data/tractor/EUO" "${C:?}/results" "${C:?}/logs" "${FAKE_SLURM_DIR:?}"/*

section "CP-16 (layout): each stratum's Tractor files and ancestries.txt; k = 1 gets one ancdose file"
TD="${W}/cp16b"; rm -rf "${TD:?}"; mkdir -p "${TD}/handoff/local_ancestry/flare" "${C}/results/strata" "${C}/logs"
printf 'S%04d\n' $(seq 1 60) > "${TD}/all.txt"; head -40 "${TD}/all.txt" > "${C}/results/strata/ADM.samples.txt"; tail -20 "${TD}/all.txt" > "${C}/results/strata/EUO.samples.txt"
python3 -I "${C}/tests/toy/make_toy_flare.py" "${TD}/handoff/local_ancestry/flare/chr22.anc.vcf.gz" "${TD}/all.txt" 60 EUR,AFR chr22 5 "pure=$(paste -sd, "${C}/results/strata/EUO.samples.txt")" >/dev/null
printf 'anc_index\tlabel\n0\tEUR\n1\tAFR\n' > "${TD}/handoff/local_ancestry/flare_index_map.tsv"
printf '# run_id\tcp16b\n# lai_method\tflare\npath\tsha256\tbytes\trole\n' > "${TD}/handoff/manifest.tsv"
bash "${C}/bin/la_flare_to_tractor.sh" "${TD}/handoff/local_ancestry/flare/chr22.anc.vcf.gz" "${TD}/handoff/local_ancestry/flare_index_map.tsv" "${C}/data/tractor/cohort/chr22" "${C}/tests/toy/fake_extract_tracts_flare.py" >/dev/null 2>&1
lay() { (cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" HANDOFF_DIR="${TD}/handoff" STRATA_LIST=ADM,EUO FAKE_SBATCH_RUN=1 sbatch --parsable "$@" 2>&1 | head -1); }
jid="$(lay --output="${C}/logs/lanc_%j.out" slurm/submit_tractor_layout.sh ancestries)"
[[ "$(paste -sd, "${C}/data/tractor/ADM/ancestries.txt" 2>/dev/null)" == "AFR,EUR" && "$(paste -sd, "${C}/data/tractor/EUO/ancestries.txt" 2>/dev/null)" == "EUR" ]] \
    && grep -q "Stratum EUO: haplotype shares EUR=1.000000 AFR=0.000000 -> EUR" "${C}/logs/lanc_${jid}.out" \
    && ok "ancestries: the admixed stratum gets AFR,EUR, the EUR-only one EUR (shares logged; LA_MIN_SHARE 0.01)" || bad "ancestries: $(cat "${C}/logs/lanc_${jid}.out" 2>&1 | tail -3)"
jid="$(lay --array=21,43 --output="${C}/logs/lay_%A_%a.out" slurm/submit_tractor_layout.sh split)"
cols() { zcat "$1" | head -1 | cut -f6- | tr '\t' '\n'; }
A="${C}/data/tractor/ADM/chr22"; E="${C}/data/tractor/EUO/chr22"
[[ -s "${A}.hapcount.AFR.txt.gz" && -s "${A}.hapcount.EUR.txt.gz" && -s "${A}.dosage.AFR.txt.gz" && -s "${A}.dosage.EUR.txt.gz" ]] \
    && [[ "$(cols "${A}.dosage.AFR.txt.gz")" == "$(cat "${C}/results/strata/ADM.samples.txt")" && "$(cols "${E}.ancdose.EUR.tsv.gz")" == "$(cat "${C}/results/strata/EUO.samples.txt")" ]] \
    && [[ -s "${E}.ancdose.EUR.tsv.gz" && "$(ls "${C}/data/tractor/EUO" | grep -c 'hapcount')" -eq 0 ]] \
    && ok "split (tasks 21, 43 = chr22 of each stratum): ADM hapcount + dosage for AFR and EUR, EUO only chr22.ancdose.EUR.tsv.gz; columns = each samples.txt" || bad "split: $(ls "${C}/data/tractor/ADM" "${C}/data/tractor/EUO" 2>&1)"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    same="$("${REAL_RSCRIPT}" -e 'suppressPackageStartupMessages(library(data.table)); a <- commandArgs(TRUE)
        e <- fread(a[1]); d1 <- fread(a[2]); d2 <- fread(a[3]); s <- names(e)[-(1:5)]
        cat(identical(as.matrix(e[, ..s]), as.matrix(d1[, ..s]) + as.matrix(d2[, ..s])), "\n")' \
        "${E}.ancdose.EUR.tsv.gz" "${C}/data/tractor/cohort/chr22.dosage.EUR.txt.gz" "${C}/data/tractor/cohort/chr22.dosage.AFR.txt.gz" 2>&1)"
    [[ "$same" == "TRUE " ]] && ok "the k=1 ancdose is the hard-call ALT count summed over every ancestry (the genotype)" || bad "ancdose sum: $same"
fi
out="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" RUN_TRACTOR_PREP=true "$L" --dry-run 2>&1)"
has "$out" "STEPS 0b-0d: Submitting the Tractor extraction and the per-stratum layout" \
    && grep -q 'Tractor layout: each stratum.s ancestries: sbatch .*--dependency=afterok:dry2:dry1 ' <<< "$out" \
    && grep -q 'Tractor layout: 4 strata x 22 chromosomes: sbatch .*--dependency=afterok:dry3 --array=0-87 ' <<< "$out" \
    && grep -q 'GWAS mrd (binary) / AFR, 22 chromosomes: sbatch .*--dependency=afterok:dry4:dry1:dry5 ' <<< "$out" && ! has "$out" "WARNING: missing" \
    && ok "RUN_TRACTOR_PREP=true (a binary trait declared: SB, since 11 Dec 2026, D1): extraction, then ancestries (after it and step 0), then the 88-task layout; every GWAS array waits on the layout and step 0 (and, with BINARY_RELATEDNESS=auto, a binary one on step 1a)" || bad "prep wiring: $(grep 'Tractor\|GWAS mrd (binary) / AFR' <<< "$out")"
# the launcher's pre-flight checks the lai env holds Tractor's script for the bundle's method (placed by hand)
mv "${W}/envs/lai/bin/extract_tracts_flare.py" "${W}/envs/lai/extract_tracts_flare.py.away"
out="$(cd /tmp && env "${SITE[@]}" RUN_TRACTOR_PREP=true "$L" --dry-run 2>&1)"
mv "${W}/envs/lai/extract_tracts_flare.py.away" "${W}/envs/lai/bin/extract_tracts_flare.py"
has "$out" "WARNING: missing ${W}/envs/lai/bin/extract_tracts_flare.py (Tractor's extraction script for lai_method flare" \
    && ok "RUN_TRACTOR_PREP=true on a FLARE bundle with no extract_tracts_flare.py in the lai env: the pre-flight names it (a launch refuses)" || bad "extractor pre-flight flare: $(grep -i 'extract\|missing' <<< "$out" | head -3)"
HX="${W}/cp16x/handoff"; mkdir "${W}/cp16x" && cp -r "${C}/data/handoff" "$HX"   # a work dir reused from an earlier run fails here, loudly
sed -i '0,/^path\t/s//# lai_method\trfmix2\npath\t/' "${HX}/manifest.tsv"
mv "${W}/envs/lai/bin/extract_tracts.py" "${W}/envs/lai/extract_tracts.py.away"
out="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$HX" RUN_TRACTOR_PREP=true "$L" --dry-run 2>&1)"
mv "${W}/envs/lai/extract_tracts.py.away" "${W}/envs/lai/bin/extract_tracts.py"
out2="$(cd /tmp && env "${SITE[@]}" HANDOFF_DIR="$HX" RUN_TRACTOR_PREP=true "$L" --dry-run 2>&1)"
has "$out" "Local ancestry for Tractor: lai_method rfmix2" && has "$out" "WARNING: missing ${W}/envs/lai/bin/extract_tracts.py (Tractor's extraction script for lai_method rfmix2" \
    && ! has "$out2" "extract_tracts.py (Tractor's extraction script" \
    && ok "RUN_TRACTOR_PREP=true on an rfmix2 bundle: the pre-flight names a missing extract_tracts.py, and is silent about it once it is there" || bad "extractor pre-flight rfmix2: $(grep -i 'extract\|lai_method' <<< "$out" | head -3)"
rm -rf "${C:?}/data/tractor/cohort" "${C:?}/data/tractor/ADM" "${C:?}/data/tractor/EUO" "${C:?}/results" "${C:?}/logs" "${FAKE_SLURM_DIR:?}"/*

section "Nextflow: the adapter module skips a stratum below MIN_STRATUM_N as the SLURM path does; it chooses the unrelated sets as the SLURM path does (RL-4)"
NFM="${C}/modules/local/tractor_genesis_adapter/main.nf"
[[ "$(grep -c 'emit: \(sumstats\|genomic_order\|top_hits\|null_model\), optional: true' "$NFM")" -eq 4 ]] && grep -q 'path("${prefix}.run_counts.tsv"),  *emit: run_counts$' "$NFM" \
    && ! grep -q 'emit: \(sumstats\|genomic_order\|top_hits\|null_model\)$' "$NFM" \
    && ok "TRACTOR_GENESIS: every results output optional (a skipped stratum writes none), run_counts.tsv always emitted" || bad "module outputs: $(grep emit "$NFM")"
# RL-4 (1 Dec 2026): the Nextflow path chooses each analysis's unrelated set with the same script and rules, and applies the auto decision
NFU="${C}/modules/local/unrelated_set/main.nf"
grep -q "unrelated_set.R" "$NFU" && grep -q -- '--mode ${mode}' "$NFU" && grep -q -- '--analyses ${meta.group}' "$NFU" && grep -q -- '--seed ${params.survival_tie_seed}' "$NFU" \
    && grep -q -- '--warn_share ${params.survival_removed_warn_share}' "$NFU" && grep -q -- '--call_rate_bed ${bed.baseName}' "$NFU" \
    && grep -qE "^ +survival_relatedness += 'auto'" "${C}/nextflow.config" && grep -qE '^ +survival_tie_seed += 20261201 ' "${C}/nextflow.config" && grep -qE '^ +survival_kin_thresh += 0.0884 ' "${C}/nextflow.config" \
    && grep -q -- '--relatedness_decision relatedness/${rel_counts.name} --relatedness_analysis ${meta.tractor_group}' "$NFM" && grep -q "path(relatedness, stageAs: 'relatedness/\*')" "$NFM" \
    && grep -q 'UNRELATED_SET(' "${C}/subworkflows/gwas/main.nf" && grep -q 'UNRELATED_SET_POOLED(' "${C}/main.nf" \
    && grep -q -- '--relatedness_analysis POOLED' "${C}/modules/local/gxg_interaction/main.nf" && grep -q -- '--relatedness_analysis POOLED' "${C}/modules/local/prs_admixed/main.nf" \
    && grep -q 'choose each analysis.s unrelated set on the PC-Relate kinship' "${C}/main.nf" \
    && ok "Nextflow (RL-4): UNRELATED_SET runs bin/unrelated_set.R with the SLURM path's rule (mode, threshold, warn share, seed, call rates) per Tractor group, TRACTOR_GENESIS gets its decision, GxG and PRS validation POOLED's; survival_relatedness = 'auto'; no kinship: an error at the start" \
    || bad "nextflow relatedness wiring"
# ... and its script, run as Nextflow would (the shell block, the Groovy values filled in), decides exactly as step 1a does for the same people
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1 \
   && ! grep -q "placeholder rds" "${C}/data/handoff/structure/cohort.pcrelate.kinship.rds"; then
    TN="${W}/nfu"; rm -rf "${TN:?}"; mkdir -p "${TN}/bin"; cp "${C}/data/handoff/structure/cohort.pcrelate.kinship.rds" "${TN}/kin.rds"
    "${REAL_RSCRIPT}" -e 'f <- commandArgs(TRUE)[1]; m <- readRDS(f); r <- function(a, b) { m[a, b] <<- 0.25; m[b, a] <<- 0.25 }; r("S005", "S006"); r("S001", "S003"); saveRDS(m, f)' "${TN}/kin.rds"
    printf '#!/bin/sh\nexec "%s" "%s/bin/unrelated_set.R" "$@"\n' "${REAL_RSCRIPT}" "${C}" > "${TN}/bin/unrelated_set.R"; chmod +x "${TN}/bin/unrelated_set.R"
    python3 - "$NFU" "${TN}/run.sh" "${C}/data/handoff" "${TN}/kin.rds" <<'EOF'
import sys
src, out, hd, kin = sys.argv[1:5]
s = open(src).read(); b = s[s.index('script:'):]; b = b[b.index('"""') + 3:]; b = b[:b.index('cat <<-END_VERSIONS')]
b = b.replace('\\\\', '\x00').replace('\\$', '$').replace('\x00', '\\')
for k, v in {'${fam}': hd + '/genotypes/cohort.hardcall.maf01.fam', '${phenotype}': hd + '/phenotypes/phenotypes.tsv', '${kinship}': kin, '${mode}': 'auto',
             '${meta.group}': 'POOLED', '${params.survival_kin_thresh}': '0.0884', '${params.survival_removed_warn_share}': '0.05',
             '${params.survival_tie_seed}': '20261201', '${bed.baseName}': hd + '/genotypes/cohort.hardcall.maf01', '${args}': '',
             '${bin_mode}': 'none'}.items():
    b = b.replace(k, v)
open(out, 'w').write(b)
EOF
    out="$(cd "$TN" && PATH="${TN}/bin:${PATH}" GWAS_QC_DIR="${TN}/qc" bash run.sh 2>&1)"; rc=$?
    (cd "$TN" && GWAS_QC_DIR="${TN}/qc2" "${REAL_RSCRIPT}" "${C}/bin/unrelated_set.R" --kinship kin.rds --mode auto --analyses POOLED \
        --call_rate_bed "${C}/data/handoff/genotypes/cohort.hardcall.maf01" --out_prefix s1a/unrelated >/dev/null 2>&1)
    [[ $rc -eq 0 && "$(wc -l < "${TN}/members.txt")" -eq 8 ]] && cmp -s "${TN}/unrelated.POOLED.kept.txt" "${TN}/s1a/unrelated.POOLED.kept.txt" \
        && [[ "$(grep -v '^##' "${TN}/unrelated.counts.tsv" | cut -f1-7)" == "$(grep -v '^##' "${TN}/s1a/unrelated.counts.tsv" | cut -f1-7)" ]] \
        && grep -qP '^POOLED\t8\t2\t6\t0.25\tfrailty\t' "${TN}/unrelated.counts.tsv" \
        && ok "UNRELATED_SET's shell block (members: the .fam IIDs with a phenotype row, 8) gives step 1a's set and decision for the same people (2 of 8 related: frailty)" || bad "nextflow unrelated set: rc=$rc $(tail -3 <<< "$out")"
fi

section "GxG: missing sumstats are left out and named; none at all stops the task; a survival trait keeps the primary model's children (RL-3)"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"; mkdir -p "${C}/results/gwas/os" "${C}/logs"
echo x | gzip > "${C}/results/gwas/os/POOLED.ivw_descriptive.sumstats.gz"; echo x | gzip > "${C}/results/gwas/os/EUR.sumstats.gz"
# step 1a's decision table, as it writes it (the GxG and PRS tasks of a survival trait read it)
mk_decision() { mkdir -p "${C}/results/relatedness"
    { printf '## seed=20261201\n## sample_subset=none\n## het_exclude=outliers\n## threshold=0.0884\nanalysis\tn_candidates\tn_removed\tn_kept\tshare_removed\tprimary\tkept_file\treason\n'
      for a in EUR AFR AMR MIX POOLED; do printf '%s\t2\t0\t2\t0\tunrelated\tunrelated.%s.kept.txt\tSURVIVAL_RELATEDNESS=auto: 0 of 2\n' "$a" "$a"; done; } > "${C}/results/relatedness/unrelated.counts.tsv"; }
mk_decision
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" LOG_DIR="${C}/logs" FAKE_SBATCH_RUN=1 sbatch --parsable --array=0-4 \
        --output="${C}/logs/gxg_%A_%a.out" slurm/submit_gxg_array.sh os survival 2>&1)"
jid="$(head -1 <<< "$out")"
lg="${C}/logs/gxg_${jid}_0.out"
has "$(cat "$lg" 2>/dev/null)" "left out of hit selection: AFR AMR MIX" && grep -q "stub Rscript: .*--sumstats ${C}/results/gwas/os/POOLED.ivw_descriptive.sumstats.gz,${C}/results/gwas/os/EUR.sumstats.gz " "$lg" \
    && ok "two of five sumstats present (POOLED + the bundle's 4 strata): the task runs on those two and names the three left out" || bad "gxg partial: $(tail -5 "$lg" 2>&1)"
grep -q -- "--tractor_prefix ${C}/data/tractor/all_chr --ancestries AFR,AMR,EUR" "$lg" && ok "pooled task: --ancestries from data/tractor/ancestries.txt" || bad "gxg ancestries: $(grep stub "$lg")"
grep -q -- "--time_col os_time --event_col os_event " "$lg" && ok "GxG survival columns: os_time / os_event" || bad "gxg columns: $(grep stub "$lg")"
grep -q -- "--survival_relatedness auto --relatedness_decision ${C}/results/relatedness/unrelated.counts.tsv --relatedness_analysis POOLED --het_flags ${C}/data/handoff/qc/heterozygosity_flags.tsv --het_exclude outliers " "$lg" \
    && grep -q -- "--relatedness_analysis AFR " "${C}/logs/gxg_${jid}_1.out" && grep -q -- "--relatedness_analysis MIX " "${C}/logs/gxg_${jid}_4.out" \
    && ok "GxG of a survival trait (RL-3): step 1a's decision of its analysis (task 0 POOLED, then each stratum), and the heterozygosity outliers left out as in the GWAS" || bad "gxg relatedness: $(grep stub "$lg")"
[[ "$(grep -l 'Completed GxG' "${C}"/logs/gxg_"${jid}"_*.out | wc -l)" -eq 5 ]] && ok "all 5 GxG tasks completed (pipefail no longer kills them)" || bad "gxg tasks completed: $(grep -L 'Completed GxG' "${C}"/logs/gxg_"${jid}"_*.out)"
grep -q -- "--geno ${C}/data/handoff/genotypes/cohort.hardcall.maf01 " "$lg" && ! grep -q -- '--geno "${DATA_DIR}/genotypes/cohort"' "${C}/slurm/submit_gxg_array.sh" \
    && ok "GxG genotypes: the bundle's HANDOFF_DIR/genotypes/cohort.hardcall.maf01 (not data/genotypes/cohort, which nothing writes)" || bad "gxg geno: $(grep stub "$lg")"
GB="${C}/data/handoff/genotypes/cohort.hardcall.maf01.bed"; mv "$GB" "${W}/gxg_bed.away"
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" LOG_DIR="${C}/logs" FAKE_SBATCH_RUN=1 sbatch --parsable --array=0 \
        --output="${C}/logs/gxgnogeno_%A_%a.out" slurm/submit_gxg_array.sh os survival 2>&1)"
jid="$(head -1 <<< "$out")"
grep -q "ERROR: GxG genotypes missing: ${GB}" "${C}/logs/gxgnogeno_${jid}_0.out" && ! grep -q 'stub Rscript' "${C}/logs/gxgnogeno_${jid}_0.out" \
    && ok "GxG task without the bundle's .bed: fails before R, naming the file" || bad "gxg no geno: $(tail -3 "${C}/logs/gxgnogeno_${jid}_0.out")"
out="$(cd /tmp && env "${SITE[@]}" RUN_GXG=true "$L" --dry-run 2>&1)"; rc=$?
o2="$(cd /tmp && env "${SITE[@]}" RUN_GXG=true "$L" 2>&1)"; rc2=$?
[[ $rc -eq 0 && $rc2 -eq 2 ]] && has "$out" "WARNING: missing ${GB} (RUN_GXG=true; a launch would refuse)" && has "$o2" "REFUSED: missing ${GB} (RUN_GXG=true" \
    && ok "RUN_GXG=true without the bundle's genotypes: the dry run warns, a launch refuses before queuing" || bad "launcher gxg geno: rc=$rc/$rc2 $(grep -h 'missing' <<< "$out$o2")"
mv "${W}/gxg_bed.away" "$GB"
rm -f "${C}"/results/gwas/os/*.sumstats.gz
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" LOG_DIR="${C}/logs" FAKE_SBATCH_RUN=1 sbatch --parsable \
        --output="${C}/logs/gxgnone_%A_%a.out" slurm/submit_gxg_array.sh os survival 2>&1)"
jid="$(head -1 <<< "$out")"
grep -q "ERROR: no sumstats for os" "${C}/logs/gxgnone_${jid}_0.out" && grep -q "^${jid}_0|FAILED|1:0" "${FAKE_SLURM_DIR}/sacct.db" \
    && ok "no sumstats at all: the task fails, saying so" || bad "gxg none: $(tail -3 "${C}/logs/gxgnone_${jid}_0.out")"
echo x | gzip > "${C}/results/gwas/os/EUR.sumstats.gz"; mkdir -p "${C}/results/gwas/mrd"; echo x | gzip > "${C}/results/gwas/mrd/EUR.sumstats.gz"
rm -f "${C}/results/relatedness/unrelated.counts.tsv"
gx() { local o; o="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" LOG_DIR="${C}/logs" FAKE_SBATCH_RUN=1 "$@" sbatch --parsable --array=0 --output="${C}/logs/gxgrel_%A_%a.out" slurm/submit_gxg_array.sh "${GXT[@]}" 2>&1)"; cat "${C}/logs/gxgrel_$(head -1 <<< "$o")_0.out"; }
GXT=(os survival); o1="$(gx)"; o2="$(gx SURVIVAL_RELATEDNESS=frailty)"; GXT=(mrd binary); o3="$(gx)"; o4="$(gx HET_OUTLIERS=keep BINARY_RELATEDNESS=grm)"
has "$o1" "ERROR: ${C}/results/relatedness/unrelated.counts.tsv is missing (step 1a writes it; SURVIVAL_RELATEDNESS=auto)" && ! has "$o1" "stub Rscript" \
    && grep -q -- '--survival_relatedness frailty --het_flags' <<< "$o2" && ! grep -q -- '--relatedness_decision' <<< "$o2" \
    && has "$o3" "ERROR: ${C}/results/relatedness/unrelated.counts.tsv is missing (step 1a writes it; BINARY_RELATEDNESS=auto)" && ! has "$o3" "stub Rscript" \
    && grep -q -- '--binary_relatedness grm --het_flags' <<< "$o4" && ! grep -q -- '--relatedness_decision\|--survival_relatedness' <<< "$o4" && grep -q -- "--het_flags ${C}/data/handoff/qc/heterozygosity_flags.tsv --het_exclude none" <<< "$o4" \
    && ok "GxG: a survival or binary (BINARY_RELATEDNESS=auto, 2 Dec 2026) task without step 1a's decision stops, naming it; frailty / grm: everyone (no decision needed, said in the analysis table); the heterozygosity outliers left out (exclude) or kept (keep)" \
    || bad "gxg relatedness variants: $(tail -2 <<< "$o1") | $(grep stub <<< "$o2$o3$o4")"
GXT=(os survival); o5="$(gx SURVIVAL_RELATEDNESS=spagrm)"; mk_decision; GXT=(mrd binary); o6="$(gx)"
grep -q -- '--survival_relatedness spagrm --het_flags' <<< "$o5" && ! grep -q -- '--relatedness_decision' <<< "$o5" && ! has "$o5" "is missing (step 1a" \
    && ok "GxG of a survival trait with SURVIVAL_RELATEDNESS=spagrm (2 Dec 2026): everyone, no step 1a decision needed" || bad "gxg spagrm: $(grep 'stub\|ERROR' <<< "$o5")"
grep -q -- "--binary_relatedness auto --relatedness_decision ${C}/results/relatedness/unrelated.counts.tsv --relatedness_analysis POOLED " <<< "$o6" \
    && ok "GxG of a binary trait (BINARY_RELATEDNESS=auto): step 1a's decision of its analysis, as the binary GWAS" || bad "gxg binary: $(grep 'stub\|ERROR' <<< "$o6")"
mk_decision

section "PRS: ancestries from data/tractor/ancestries.txt; proportions must name the same ones; survival validation on the primary model's children (RL-3)"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/logs"; mkdir -p "${C}/logs"; mk_decision
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" FAKE_SBATCH_RUN=1 sbatch --parsable --output="${C}/logs/prs_%A_%a.out" slurm/submit_prs_array.sh os 2>&1)"
jid="$(head -1 <<< "$out")"
grep -q -- "--ancestries AFR,AMR,EUR --ancestry_props EUR:0.35,AFR:0.15,AMR:0.50" "${C}/logs/prs_${jid}_1.out" && ok "PRS gets --ancestries AFR,AMR,EUR from the file" || bad "prs ancestries: $(grep stub "${C}/logs/prs_${jid}_1.out")"
grep -q -- "--trait os --trait_type survival --time_col os_time --event_col os_event " "${C}/logs/prs_${jid}_1.out" && ok "PRS validation gets os_time / os_event" || bad "prs columns: $(grep stub "${C}/logs/prs_${jid}_1.out")"
grep -q -- "--survival_relatedness auto --relatedness_decision ${C}/results/relatedness/unrelated.counts.tsv --relatedness_analysis POOLED --het_flags ${C}/data/handoff/qc/heterozygosity_flags.tsv --het_exclude outliers" "${C}/logs/prs_${jid}_1.out" \
    && ok "PRS validation of a survival trait (RL-3): step 1a's decision of the whole-cohort analysis (POOLED), and the heterozygosity outliers left out" || bad "prs relatedness: $(grep stub "${C}/logs/prs_${jid}_1.out")"
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" FAKE_SBATCH_RUN=1 SURVIVAL_RELATEDNESS=spagrm sbatch --parsable --output="${C}/logs/prssg_%A_%a.out" slurm/submit_prs_array.sh os 2>&1)"
jid="$(head -1 <<< "$out")"
grep -q -- "--survival_relatedness spagrm --het_flags" "${C}/logs/prssg_${jid}_1.out" && ! grep -q -- "--relatedness_decision" "${C}/logs/prssg_${jid}_1.out" \
    && ok "PRS validation of a survival trait with SURVIVAL_RELATEDNESS=spagrm: everyone, no step 1a decision" || bad "prs spagrm: $(grep 'stub\|ERROR' "${C}/logs/prssg_${jid}_1.out")"
# the validation itself (real R, --method validate on two score files): unrelated -> the POOLED set only; frailty -> everyone, said so
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TV="${W}/prsval"; rm -rf "${TV:?}"; mkdir -p "${TV}/rel"
    "${REAL_RSCRIPT}" "${C}/tests/toy/make_toy_tractor.R" "${TV}/toy" 120 20 AFR,EUR >/dev/null
    awk -F'\t' 'NR == 1 {print "#IID\tSCORE1_AVG"; next} {print $2 "\t" (NR % 7) / 7}' "${TV}/toy.phenotypes.tsv" > "${TV}/m.a.scores.sscore"
    { printf 'IID\tgrafanc_group\tn_snps\tobserved_het\texpected_het\tF\tz\tz_reference\tflag\n'; awk -F'\t' 'NR > 1 {print $2 "\tEUR\t1\t0.3\t0.3\t0\t" (NR == 2 ? 5 : 0) "\tgroup\t" (NR == 2 ? "outlier_low_F" : "none")}' "${TV}/toy.phenotypes.tsv"; } > "${TV}/het.tsv"
    grep -v '^T000[1-9]$' "${TV}/toy.samples.txt" | { echo "# unrelated set of the analysis POOLED"; cat; } > "${TV}/rel/unrelated.POOLED.kept.txt"
    dec() { { printf '## seed=20261201\n## sample_subset=none\n## het_exclude=outliers\n## threshold=0.0884\nanalysis\tn_candidates\tn_removed\tn_kept\tshare_removed\tprimary\tkept_file\treason\n'
              printf 'POOLED\t119\t%s\t%s\t%s\t%s\tunrelated.POOLED.kept.txt\tSURVIVAL_RELATEDNESS=auto: %s of 119 candidates: the primary model is %s\n' "$1" "$((119 - $1))" "$2" "$3" "$1" "$3"; } > "${TV}/rel/unrelated.counts.tsv"; }
    pv() { (cd "$TV" && GWAS_QC_DIR="${TV}/qc" "${REAL_RSCRIPT}" "${C}/bin/calculate_prs_admixed.R" --method validate --phenotype toy.phenotypes.tsv --trait os --trait_type survival \
            --time_col os_time --event_col os_event --het_flags het.tsv --het_exclude outliers --survival_relatedness auto --relatedness_decision rel/unrelated.counts.tsv --output_prefix "$1" 2>&1); }
    dec 8 0.0672 unrelated; o1="$(pv vu)"; r1=$?
    dec 8 0.0672 frailty; o2="$(pv vf)"; r2=$?
    a1="$(cat "${TV}/vu.validation_analysis.tsv" 2>/dev/null)"; a2="$(cat "${TV}/vf.validation_analysis.tsv" 2>/dev/null)"
    [[ $r1 -eq 0 && $r2 -eq 0 ]] && grep -qP '^n_phenotype_rows\t111$' <<< "$a1" && grep -qP '^n_phenotype_rows\t119$' <<< "$a2" \
        && grep -qP '^relatedness\tunrelated \(SURVIVAL_RELATEDNESS=auto: 8 of 119 candidates\): the unrelated set of POOLED, unrelated.POOLED.kept.txt, as the survival GWAS$' <<< "$a1" \
        && grep -qP '^relatedness\tfrailty \(SURVIVAL_RELATEDNESS=auto: 8 of 119 candidates\): everyone, relatives kept: the validation.s Cox model \(C-index, hazard ratio\) has no kinship model' <<< "$a2" \
        && grep -qP '^heterozygosity\toutliers excluded .*: 1 of 120 \(0 outlier_high_F, 1 outlier_low_F\)' <<< "$a1" \
        && grep -qP '^prs_validation_unrelated_set\tNA\tNA\tNA\t119\t111\t8\t' "${TV}"/qc/accounting.d/*.tsv \
        && ok "PRS validation (real R): the outlier left out (120 -> 119); POOLED unrelated -> its set only (119 -> 111), frailty -> everyone (119), each said in validation_analysis.tsv with the share" \
        || bad "prs validation relatedness: r=$r1/$r2 $(tail -3 <<< "$o1") | $a1 | $a2"
fi
printf 'AFR\nEUR\n' > "${C}/data/tractor/ancestries.txt"
out="$(cd "$C" && env "${SITE[@]}" GWAS_REPO="$C" FAKE_SBATCH_RUN=1 sbatch --parsable --output="${C}/logs/prsbad_%A_%a.out" slurm/submit_prs_array.sh os 2>&1)"
jid="$(head -1 <<< "$out")"
grep -q "PRS_ANCESTRY_PROPS (EUR:0.35,AFR:0.15,AMR:0.50) names AFR,AMR,EUR, but .*lists AFR,EUR" "${C}/logs/prsbad_${jid}_1.out" && ok "proportions naming other ancestries than the file: refused" || bad "prs mismatch: $(tail -2 "${C}/logs/prsbad_${jid}_1.out")"
printf 'AFR\nAMR\nEUR\n' > "${C}/data/tractor/ancestries.txt"

section "Colocalization: per trait, refuses without coloc / susieR / hyprcoloc"
out="$(cd /tmp && env "${SITE[@]}" RUN_COLOC=true "$L" --dry-run 2>&1)"
cl="$(grep '\[DRY-RUN\] colocalization' <<< "$out")"
[[ "$(wc -l <<< "$cl")" -eq 3 ]] && grep -q 'colocalization mrd_level .*--dependency=afterok:dry15 .*coloc_mrd_level_%A_%a.out' <<< "$cl" \
    && grep -q 'colocalization os .*--dependency=afterok:dry17 ' <<< "$cl" && ok "one coloc array per trait (three traits since 11 Dec 2026, D1), each waiting on its own combine job" || bad "coloc dry run: $cl"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os RUN_COLOC=true FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"
grep -q "stub Rscript: .*run_colocalization.R --gwas ${C}/results/gwas/os/POOLED.ivw_descriptive.sumstats.gz .*--output_prefix ${C}/results/coloc/os/eqtl " "${C}"/logs/coloc_os_*_1.out \
    && ok "coloc reads results/gwas/os/POOLED.ivw_descriptive.sumstats.gz and writes results/coloc/os/" || bad "coloc paths: $(grep stub "${C}"/logs/coloc_os_*_1.out)"
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os RUN_COLOC=true FAKE_R_MISSING=hyprcoloc FAKE_SBATCH_RUN=1 RR_SACCT_WAIT=0 "$L" 2>&1)"
RD="$(ls -d "${C}"/results/run_record/*/ | head -1)"
grep -q "REFUSED: colocalization needs the R packages coloc, susieR and hyprcoloc" "${C}"/logs/coloc_os_*_1.out && grep -q "MISSING hyprcoloc" "${C}"/logs/coloc_os_*_1.out \
    && [[ "$(awk -F'\t' 'NR > 1 && $1 == "coloc" && $14 == 3' "${RD%/}/trace.tsv" | wc -l)" -eq 6 ]] \
    && ok "hyprcoloc missing: all 6 coloc tasks refuse (exit 3), naming it" || bad "coloc refusal: $(tail -3 "${C}"/logs/coloc_os_*_1.out)"

section "Colocalization script: --qtl_types honoured, OPERA switchable, unused options refused, every coloc error recorded (30 Nov 2026)"
CO="${C}/bin/run_colocalization.R"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "susieR"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/coloc"; rm -rf "${TD:?}"; mkdir -p "${TD}/qtl" "${TD}/lib" "${TD}/pkg/R"
    # toy GWAS (SNP BETA SE P) and eQTL table: gene G1 on v1..v12, gene G2 on bad1..bad12; a Tractor-style
    # table without BETA / SE
    { printf 'SNP\tBETA\tSE\tP\n'; for i in $(seq 1 12); do printf 'v%d\t0.1\t0.05\t0.04\nbad%d\t0.1\t0.05\t0.04\n' "$i" "$i"; done; } > "${TD}/gwas.tsv"
    { printf 'ID\tBETA_TOTAL\tSE_TOTAL\tP_TOTAL\tBETA_EUR\tSE_EUR\n'; for i in $(seq 1 12); do printf 'v%d\t0.1\t0.05\t0.04\t0.1\t0.05\n' "$i"; done; } > "${TD}/tractor.tsv"
    { printf 'variant_id\tgene\tbeta\tse\tpvalue\n'; for i in $(seq 1 12); do printf 'v%d\tG1\t0.2\t0.05\t1e-4\nbad%d\tG2\t0.2\t0.05\t1e-4\n' "$i" "$i"; done; } | gzip > "${TD}/qtl/eqtl.harmonized.tsv.gz"
    # --qtl_sdy 1: the toy QTL has no n / maf column, and coloc needs sdY or N + MAF for a quantitative
    # trait; since 9 Dec the script stops rather than hand coloc a dataset it would reject per gene
    co() { (cd "$TD" && R_LIBS="${TD}/lib" "${REAL_RSCRIPT}" "$CO" --gwas gwas.tsv --qtl_dir qtl --qtl_sdy 1 --output_prefix out "$@" 2>&1); }
    out="$(co --qtl_types eqtl --region 1:1-2 --max_causal 5)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "not implemented: --region, --max_causal (parsed but never used by this script" \
        && ok "--region / --max_causal (parsed, never used): the run stops naming them, not ignored" || bad "unused opts: rc=$rc $(tail -2 <<< "$out")"
    # 18 Dec 2026: the R "OPERA fallback" is the SMR method now (--methods smr); --methods opera runs the OPERA
    # program only and needs --geno, so these checks use smr
    out="$(co --qtl_types eqtl --methods smr)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "Testing 2 genes across 1 QTL types" && has "$out" "coloc.susie not run (--methods does not name coloc_susie)" \
        && [[ "$(cut -f2 "${TD}/out.smr.tsv" | tail -n +2 | sort -u | paste -sd, -)" == eqtl ]] && [[ ! -e "${TD}/out.opera.tsv" ]] \
        && ok "--qtl_types eqtl honoured (one type, not all six); --methods smr runs the R SMR test only (no OPERA table)" || bad "qtl_types: rc=$rc $(tail -4 <<< "$out")"
    out="$(co --qtl_types eqtl --methods opera --no_opera)"; rc=$?
    [[ $rc -eq 0 ]] && has "$out" "OPERA not run (--no_opera)" && ! has "$out" "Testing 2 genes" && ! has "$out" "needs --geno" \
        && ok "--no_opera switches OPERA off, before its --geno check" || bad "no_opera: rc=$rc $(tail -3 <<< "$out")"
    out="$(co --qtl_types eqtl --methods opera)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "--methods opera needs --geno" && [[ ! -e "${TD}/out.opera.tsv" ]] \
        && ok "--methods opera without --geno stops before any work (no R stand-in)" || bad "opera no geno: rc=$rc $(tail -3 <<< "$out")"
    out="$(co --include_all_qtl_types --methods smr)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "QTL file(s) missing for --qtl_types eqtl,sqtl,pqtl,mqtl,caqtl,hqtl: qtl/sqtl.harmonized.tsv.gz" \
        && ok "--include_all_qtl_types asks for all six, and a missing QTL file stops the run, named (it used to be skipped, exit 0)" || bad "all types: rc=$rc $(tail -2 <<< "$out")"
    if ! "${REAL_RSCRIPT}" -e 'quit(status = !requireNamespace("coloc", quietly = TRUE))' >/dev/null 2>&1; then
        out="$(co --qtl_types eqtl --methods coloc_susie)"; rc=$?
        [[ $rc -ne 0 ]] && has "$out" "coloc_susie needs the R packages coloc and susieR (missing: coloc)" && ok "coloc missing with coloc_susie asked for: stops, naming it (no per-gene lines ending in exit 0)" || bad "coloc missing: rc=$rc"
        # A toy stand-in for coloc (tests only): coloc.abf errors whenever a variant is called bad*, so G2 always fails
        printf 'Package: coloc\nVersion: 0.0.1\nTitle: toy\nDescription: toy stand-in for the chassis tests.\nLicense: MIT\nAuthor: test\nMaintainer: test <t@example.org>\n' > "${TD}/pkg/DESCRIPTION"
        printf 'export(coloc.abf, coloc.susie)\n' > "${TD}/pkg/NAMESPACE"
        printf 'coloc.abf <- function(dataset1, dataset2, p1, p2, p12) { if (any(grepl("^bad", dataset1$snp))) stop("toy coloc: dataset 1 rejected")\n  list(summary = c(nsnps = length(dataset1$snp), PP.H0.abf = .1, PP.H1.abf = .1, PP.H2.abf = .1, PP.H3.abf = .1, PP.H4.abf = .6)) }\ncoloc.susie <- function(...) coloc.abf(...)\n' > "${TD}/pkg/R/coloc.R"
        if "${REAL_RSCRIPT%script}" CMD INSTALL -l "${TD}/lib" "${TD}/pkg" >/dev/null 2>&1 || R CMD INSTALL -l "${TD}/lib" "${TD}/pkg" >/dev/null 2>&1; then
            out="$(co --qtl_types eqtl --methods coloc_susie)"; rc=$?
            [[ $rc -eq 0 ]] && [[ "$(tail -n +2 "${TD}/out.coloc_errors.tsv" | cut -f1-3 | paste -sd, -)" == $'coloc_susie\teqtl\tG2' ]] && has "$out" "coloc errors: 1 of 2 test(s) failed" \
                && [[ "$(tail -n +2 "${TD}/out.coloc_susie.tsv" | cut -f2)" == G1 ]] \
                && ok "one of two genes' coloc fails: its error recorded in out.coloc_errors.tsv, the other's result kept, exit 0" || bad "coloc partial: rc=$rc $(tail -4 <<< "$out")"
            { printf 'variant_id\tgene\tbeta\tse\tpvalue\n'; for i in $(seq 1 12); do printf 'bad%d\tG2\t0.2\t0.05\t1e-4\nbad%d\tG3\t0.2\t0.05\t1e-4\n' "$i" "$i"; done; } | gzip > "${TD}/qtl/sqtl.harmonized.tsv.gz"
            out="$(co --qtl_types sqtl --methods coloc_susie)"; rc=$?
            [[ $rc -ne 0 ]] && has "$out" "every coloc test failed (2 of 2), e.g. G2: toy coloc: dataset 1 rejected; all in out.coloc_errors.tsv" && ! has "$out" "No Tier 1 results" \
                && ok "every coloc test fails: exit $rc, naming the first error and the errors file (was 'No Tier 1 results', exit 0)" || bad "coloc all fail: rc=$rc $(tail -3 <<< "$out")"
            out="$(co --gwas tractor.tsv --qtl_types eqtl --methods coloc_susie)"; rc=$?
            [[ $rc -ne 0 ]] && has "$out" "tractor.tsv has no beta / se column" && has "$out" "it has: BETA_TOTAL, SE_TOTAL, P_TOTAL, BETA_EUR, SE_EUR" \
                && ok "a Tractor table (BETA_TOTAL, BETA_<anc>, no BETA): stops up front, naming what it has (which effect coloc takes is not decided here)" || bad "coloc tractor: rc=$rc $(tail -2 <<< "$out")"
            out="$(co --qtl_types eqtl --methods coloc_susie,hyprcoloc)"; rc=$?
            has "$out" "HyPrColoc not run: --tier2_threshold (the PP4 at which a gene goes on to it) is not set" && ok "HyPrColoc without --tier2_threshold (never defined before, so it never ran): not run, and the log says so" || bad "tier2: $(tail -4 <<< "$out")"
        else
            bad "R CMD INSTALL of the toy coloc stand-in failed: coloc error-recording checks not run"
        fi
    else
        echo "  SKIP coloc is installed here: the missing-coloc check and the toy-coloc error checks are not run"
    fi
    LS="$(sed -n '/^Rscript "${SCRIPT_DIR}\/bin\/run_colocalization.R"/,/--verbose/p' "${C}/slurm/submit_full_pipeline.sh")"
    has "$LS" '--qtl_types "${QTL_TYPE}"' && ! has "$LS" "--include_all_qtl_types" && ok "STEP 4: each array task passes its own QTL type, which the script now honours" || bad "step 4 qtl type: $LS"
else
    echo "  (real R with data.table, optparse and susieR not available: colocalization script checks skipped)"
fi

section "Colocalization (9 Dec 2026): one gene column, allele-aligned matching, raw PP tables, QTL studies kept apart, divergence readers"
# The four suites run with the real R first on PATH (the fakes above include a stub Rscript); each one's
# ok / FAIL lines are relayed here, and a non-zero exit is a FAIL of its own.
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    RP="$(dirname "${REAL_RSCRIPT}"):${PATH}"
    relay() {   # relay <label> <command...>
        local label="$1"; shift; local out rc line
        out="$(env PATH="${RP}" "$@" 2>&1)"; rc=$?
        while IFS= read -r line; do
            line="${line#"${line%%[![:space:]]*}"}"
            case "$line" in "ok "*) ok "${label}: ${line#ok }" ;; "FAIL "*) bad "${label}: ${line#FAIL }" ;; esac
        done <<< "$out"
        [[ $rc -eq 0 ]] || bad "${label} exited ${rc}: $(tail -3 <<< "$out")"
    }
    relay test_coloc_match.R Rscript "${C}/tests/test_coloc_match.R" "${C}"
    relay test_coloc_run.sh bash "${C}/tests/test_coloc_run.sh" "${C}" "${W}/coloc_run"
    relay test_prepare_qtl_data.sh bash "${C}/tests/test_prepare_qtl_data.sh" "${C}" "${W}/prepare_qtl"
    relay test_coloc_divergence.sh bash "${C}/tests/test_coloc_divergence.sh" "${C}" "${W}/coloc_div"
    # 18 Dec 2026: OPERA through bin/opera_tools.py (a fake opera writes OPERA's file formats) and the
    # per-stratum QTL selection (bin/select_qtl_by_ancestry.py)
    relay test_opera_tools.py python3 -I "${C}/tests/test_opera_tools.py"
    relay test_select_qtl_by_ancestry.py python3 -I "${C}/tests/test_select_qtl_by_ancestry.py"
    out="$(env PATH="${RP}" Rscript -e 'for (f in commandArgs(TRUE)) invisible(parse(f)); cat("parsed\n")' \
           "${C}"/bin/coloc_match.R "${C}"/bin/run_colocalization.R "${C}"/bin/harmonize_qtl.R "${C}"/tests/test_coloc_match.R 2>&1)"
    has "$out" parsed && ok "the colocalization R scripts parse" || bad "coloc R parse: $out"
else
    echo "  (real R with data.table and optparse not available: colocalization suites skipped)"
fi
python3 -m py_compile "${C}/bin/prepare_qtl_data.py" "${C}/tests/nf_script_extract.py" "${C}/bin/opera_tools.py" "${C}/bin/select_qtl_by_ancestry.py" \
    && ok "bin/prepare_qtl_data.py, opera_tools.py, select_qtl_by_ancestry.py and tests/nf_script_extract.py compile" || bad "py_compile of the coloc helpers failed"

section "Common-practice engine and the 2 x 2 comparison (10 Dec 2026): SAIGE / SPACox per stratum, IVW across strata, compare_2x2.R"
# tests/test_common_practice.sh with the real R and plink2 first on PATH (a fake SAIGE and a toy SPACox package stand in
# for the tools); its ok / FAIL lines are relayed here, and a non-zero exit is a FAIL of its own.
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1 \
   && command -v plink2 >/dev/null 2>&1; then
    RP="$(dirname "${REAL_RSCRIPT}"):$(dirname "$(command -v plink2)"):${PATH}"
    relay() {   # relay <label> <command...>
        local label="$1"; shift; local out rc line
        out="$(env PATH="${RP}" "$@" 2>&1)"; rc=$?
        while IFS= read -r line; do
            line="${line#"${line%%[![:space:]]*}"}"
            case "$line" in "ok "*) ok "${label}: ${line#ok }" ;; "FAIL "*) bad "${label}: ${line#FAIL }" ;; esac
        done <<< "$out"
        [[ $rc -eq 0 ]] || bad "${label} exited ${rc}: $(tail -3 <<< "$out")"
    }
    relay test_common_practice.sh bash "${C}/tests/test_common_practice.sh" "${C}" "${W}/common_practice"
    out="$(env PATH="${RP}" Rscript -e 'for (f in commandArgs(TRUE)) invisible(parse(f)); cat("parsed\n")' \
           "${C}"/bin/common_practice.R "${C}"/bin/run_spacox.R "${C}"/bin/compare_2x2.R "${C}"/bin/meta_analyze_strata.R \
           "${C}"/tests/fakes_saige/step1_fitNULLGLMM.R "${C}"/tests/fakes_saige/step2_SPAtests.R "${C}"/tests/fakes_saige/toy_spacox.R 2>&1)"
    has "$out" parsed && ok "the common-practice R scripts and the SAIGE / SPACox stand-ins parse" || bad "common-practice R parse: $out"
else
    bad "real R with data.table, optparse and survival, or plink2, not available: the common-practice suite cannot run"
fi
bash -n "${C}/bin/common_practice_gwas.sh" && bash -n "${C}/slurm/submit_common_practice.sh" && bash -n "${C}/tests/test_common_practice.sh" \
    && ok "common_practice_gwas.sh, submit_common_practice.sh and test_common_practice.sh pass bash -n" || bad "bash -n of the common-practice scripts failed"

section "PRS, heritability, coloc: a non-zero system() exit stops the script; STEP 5 says the report is not implemented (30 Nov 2026)"
# A call site is checked when it goes through run_checked(), or assigns rc <- system(...) / system2(...) and tests
# rc on the next line. Any other system() / system2() call is unchecked. A script with no external call passes
# with 0 sites (18 Dec 2026: run_colocalization.R's only call is system2 in its OPERA tool(), rc tested; the old
# count saw neither system2 nor 0 sites as a pass).
for f in calculate_prs_admixed.R estimate_heritability.R run_colocalization.R; do
    k="$(grep -c '^[^#]*run_checked(cmd\|^[^#]*run_checked([a-z0-9_]*_cmd' "${C}/bin/${f}")"
    k2="$(awk '/^[^#]*rc <- system2?\(/ { want = NR + 1; next } NR == want && /if \(rc != 0\)|if \(!identical\(as.integer\(rc\), 0L\)\)/ { n++ } END { print n + 0 }' "${C}/bin/${f}")"
    k3="$(grep -c '^[^#]*rc <- system2\?(' "${C}/bin/${f}")"
    unchecked="$(grep -n '^\([^#]*[^_a-z.]\)\?system2\?(' "${C}/bin/${f}" | grep -v 'rc <- system2\?(')"
    [[ -z "$unchecked" && "$k2" -eq "$k3" ]] \
        && ok "${f}: every system() / system2() call's exit status is checked (${k} run_checked site(s), ${k2} rc-tested call(s))" \
        || bad "${f}: unchecked system(): ${unchecked} (rc tested ${k2} of ${k3})"
done
printf 'f <- function() {\n    system2("false")\n    rc <- system("true")\n    cat(rc)\n}\n' > "${W}/unchecked_toy.R"
unchecked="$(grep -n '^\([^#]*[^_a-z.]\)\?system2\?(' "${W}/unchecked_toy.R" | grep -v 'rc <- system2\?(')"
k2="$(awk '/^[^#]*rc <- system2?\(/ { want = NR + 1; next } NR == want && /if \(rc != 0\)|if \(!identical\(as.integer\(rc\), 0L\)\)/ { n++ } END { print n + 0 }' "${W}/unchecked_toy.R")"
[[ -n "$unchecked" && "$k2" -eq 0 ]] && ok "the system() check itself: a bare system2() and an rc never tested are both caught" || bad "system check toy: '${unchecked}' k2=${k2}"
if [[ -n "${REAL_RSCRIPT}" ]]; then
    out="$("${REAL_RSCRIPT}" -e 'for (x in parse(commandArgs(TRUE)[1])) if (is.call(x) && identical(x[[1]], as.name("<-")) && identical(x[[2]], as.name("run_checked"))) eval(x)
            r <- tryCatch(run_checked("exit 3", "toy step"), error = function(e) conditionMessage(e)); cat(r, "|", run_checked("true", "ok step"), "\n")' "${C}/bin/estimate_heritability.R" 2>&1)"
    has "$out" "toy step failed (exit 3): exit 3 | 0" && ok "run_checked: a command exiting 3 stops with its exit status and command line; exit 0 returns 0" || bad "run_checked: $out"
fi
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"
out="$(cd /tmp && env "${SITE[@]}" STRATA_LIST=EUR TRAITS_LIST=os RUN_PRS=true RUN_VALIDATION=true "$L" 2>&1)"
VJ="$(grep -l 'rr_begin validation' "${FAKE_SLURM_DIR}"/jobs/*.sh | head -1)"
if [[ -n "$VJ" ]]; then
    mkdir -p "${W}/val/prs/os"
    out="$(GWAS_REPO="$C" GWAS_RESULTS="${W}/val" TRAITS_LIST=os SLURM_JOB_ID=77 GWAS_RUN_DIR="${W}/val/rr" bash "$VJ" 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "ERROR: no ${W}/val/prs/os/*.validation.tsv (the PRS jobs write them)" && [[ ! -e "${W}/val/prs/os_all_validation.tsv" ]] \
        && ok "STEP 5 with no validation table for a trait: exits $rc, naming the pattern (the glob reached cat unmatched before)" || bad "step5 empty: rc=$rc $(tail -3 <<< "$out")"
    printf 'method\tstratum\tvalue\nprs_csx\tOVERALL\t0.6\n' > "${W}/val/prs/os/prs_csx.validation.tsv"; printf 'method\tstratum\tvalue\ngaudi\tOVERALL\t0.5\n' > "${W}/val/prs/os/gaudi.validation.tsv"
    out="$(GWAS_REPO="$C" GWAS_RESULTS="${W}/val" TRAITS_LIST=os SLURM_JOB_ID=78 GWAS_RUN_DIR="${W}/val/rr" bash "$VJ" 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(wc -l < "${W}/val/prs/os_all_validation.tsv")" -eq 3 ]] && has "$out" "NOTE: the PRS summary report is not implemented: no report is written" && ! grep -q 'report generation code' "$VJ" \
        && ok "STEP 5: the tables combined (one header, 2 rows); the log says plainly the report is not implemented (no stub, no fake report)" || bad "step5 combine: rc=$rc $(tail -3 <<< "$out")"
    printf '' > "${W}/val/prs/os/gaudi.validation.tsv"; rm -f "${W}/val/prs/os/prs_csx.validation.tsv"
    out="$(GWAS_REPO="$C" GWAS_RESULTS="${W}/val" TRAITS_LIST=os SLURM_JOB_ID=79 GWAS_RUN_DIR="${W}/val/rr" bash "$VJ" 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "ERROR: ${W}/val/prs/os/gaudi.validation.tsv is empty" && ok "STEP 5 with an empty validation table: exits $rc, naming it" || bad "step5 empty file: rc=$rc $(tail -2 <<< "$out")"
else
    bad "the STEP 5 validation job script was not found among the fake sbatch's jobs"
fi
rm -rf "${FAKE_SLURM_DIR:?}"/* "${C:?}/results" "${C:?}/logs"

section "Fine-mapping and QTL helpers: SuSiE on BETA_TOTAL, PolyFun credible sets, %||% on R < 4.4 (30 Nov 2026)"
FM="${C}/modules/local/fine_mapping_utils/main.nf"
grep -q 'bc <- intersect(c("BETA_TOTAL","BETA","beta"), names(ss))\[1\]; sec <- intersect(c("SE_TOTAL","SE","se"), names(ss))\[1\]' "$FM" && ! grep -q '"BETA_EUR"' "$FM" \
    && ok "Nextflow SUSIE_RSS: BETA_TOTAL / SE_TOTAL first; no BETA_EUR fallback (on a LAT table that was the EUR-background effect)" || bad "susie beta: $(grep -n 'bc <-' "$FM")"
if python3 -c 'import pandas' >/dev/null 2>&1; then
    TD="${W}/cs"; rm -rf "${TD:?}"; mkdir -p "$TD"
    printf 'CHR\tBP\tSNP\tA1\tA2\tPIP\tBETA_MEAN\tCREDIBLE_SET\n1\t100\trs1\tA\tG\t0.90\t0.1\t1\n1\t200\trs2\tA\tG\t0.05\t0.0\t0\n1\t300\trs3\tA\tG\t0.50\t0.1\t2\n1\t400\trs4\tA\tG\t0.01\t0.0\t0\n' > "${TD}/r.susie.tsv"
    out="$(python3 -I "${C}/bin/extract_credible_sets.py" --input "${TD}/r.susie.tsv" --output "${TD}/r.cs.tsv" 2>&1)"; rc=$?
    [[ $rc -eq 0 && "$(head -1 "${TD}/r.cs.tsv")" == $'SNP\tCHR\tBP\tPIP\tin_credible_set\tCREDIBLE_SET' && "$(tail -n +2 "${TD}/r.cs.tsv" | cut -f1 | paste -sd, -)" == "rs1,rs3" ]] \
        && has "$out" "Credible set size: 2" && ok "extract_credible_sets.py on PolyFun output: CREDIBLE_SET 0 (no set) left out, BP kept as the position" || bad "credible sets: rc=$rc $out $(cat "${TD}/r.cs.tsv")"
fi
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    TD="${W}/hq"; rm -rf "${TD:?}"; mkdir -p "$TD"
    printf 'variant\tchr\tpos\tref\talt\tgene\tbeta\tse\tp\nchr1:100:A:G\t1\t100\tA\tG\tG1\t0.1\t0.05\t0.01\nchr1:200:C:T\t1\t200\tC\tT\tG1\t0.2\t0.05\t0.001\n' > "${TD}/q.tsv"
    out="$(cd "$TD" && "${REAL_RSCRIPT}" "${C}/bin/harmonize_qtl.R" --input q.tsv --format custom --col_variant variant --col_chr chr --col_pos pos --col_ref ref --col_alt alt \
           --col_gene gene --col_beta beta --col_se se --col_pvalue p --output out 2>&1)"; rc=$?
    [[ $rc -eq 0 && -s "${TD}/out.harmonized.tsv.gz" ]] && ! has "$out" 'could not find function "%||%"' \
        && ok "harmonize_qtl.R runs on R $("${REAL_RSCRIPT}" -e 'cat(as.character(getRversion()))' 2>/dev/null) (defines %||% itself when base R has none, as before 4.4)" || bad "harmonize_qtl: rc=$rc $(tail -3 <<< "$out")"
fi

# ============================================================================
section "Synthetic clinical file for benchmarking (bin/make_synthetic_clinical.R; SYNTHETIC - NOT CLINICAL DATA)"
# The sbatch wrapper needs no R: always checked. The R test needs data.table, optparse, survival and Matrix (all in
# envs/gwas-r.yml); jsonlite is optional there (its params.json checks print "skip" without it).
out="$(DRY_RUN=1 bash "$REPO/slurm/make_synthetic_clinical.sbatch" --samples x.fam --groups g.tsv --seed 1 --out o 2>&1)"
has "$out" "[DRY-RUN] Rscript $REPO/bin/make_synthetic_clinical.R --samples x.fam --groups g.tsv --seed 1 --out o" \
    && ok "slurm/make_synthetic_clinical.sbatch passes its arguments through (DRY_RUN)" || bad "synthetic sbatch dry run: $out"
if [[ -n "${REAL_RSCRIPT}" ]] && "${REAL_RSCRIPT}" -e 'quit(status = !all(sapply(c("data.table", "optparse", "survival", "Matrix"), requireNamespace, quietly = TRUE)))' >/dev/null 2>&1; then
    out="$(PATH="$(dirname "${REAL_RSCRIPT}"):${PATH}" "${REAL_RSCRIPT}" "$REPO/tests/test_synthetic_clinical.R" "$REPO" 2>&1)"; rc=$?
    while IFS= read -r line; do
        case "$line" in "ok   "*) ok "synthetic clinical: ${line#ok   }" ;; "FAIL "*) bad "synthetic clinical: ${line#FAIL }" ;; "skip "*) echo "  (synthetic clinical: ${line#skip })" ;; esac
    done <<< "$out"
    [[ $rc -eq 0 ]] || bad "tests/test_synthetic_clinical.R exited $rc: $(tail -3 <<< "$out")"
else
    echo "  (R with data.table, optparse, survival and Matrix not available here: tests/test_synthetic_clinical.R skipped)"
fi

# ============================================================================
section "MultiSuSiE fine-mapping, STEP 2c (RUN_MULTISUSIE; slurm/submit_multisusie.sh; docs/methods/MULTISUSIE.md)"
out="$(cd /tmp && env "${SITE[@]}" "$L" --dry-run 2>&1)"
has "$out" "STEP 2c: MultiSuSiE deferred (RUN_MULTISUSIE=false)" && ! grep -q 'submit_multisusie\.sh' <<< "$out" \
    && ok "default: STEP 2c deferred, nothing submitted" || bad "default STEP 2c: $(grep -i multisusie <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" RUN_MULTISUSIE=true RUN_MRMEGA=true "$L" --dry-run 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ok "RUN_MULTISUSIE=true: the launch dry run exits 0" || bad "RUN_MULTISUSIE=true: rc=$rc $(tail -3 <<< "$out")"
nms=0
for t in $(grep -o '\[DRY-RUN\] MultiSuSiE [A-Za-z0-9_]*:' <<< "$out" | awk '{print $3}' | tr -d ':'); do
    ms="$(grep "\[DRY-RUN\] MultiSuSiE ${t}: " <<< "$out")"
    mm="$(grep "\[DRY-RUN\] MR-MEGA ${t}: " <<< "$out")"
    dms="$(grep -o -- '--dependency=afterok:[^ ]*' <<< "$ms")"; dmm="$(grep -o -- '--dependency=afterok:[^ ]*' <<< "$mm")"
    [[ -n "$dms" && "$dms" == "$dmm" ]] && grep -q -- "submit_multisusie\.sh ${t}$" <<< "$ms" && grep -q -- "--output=${C}/logs/multisusie_${t}_%j.out" <<< "$ms" \
        && ok "MultiSuSiE ${t}: one plan job, afterok on the trait's combine job (as MR-MEGA: ${dms#--dependency=afterok:}), logs under ${C}/logs" \
        || bad "MultiSuSiE ${t}: $ms (MR-MEGA: $dmm)"
    nms=$((nms + 1))
done
has "$out" "MultiSuSiE mrd_level" && has "$out" "MultiSuSiE efs" && has "$out" "MultiSuSiE os" \
    && ok "STEP 2c submits the survival and quantitative traits (efs, os, mrd_level; ${nms} plan jobs)" || bad "STEP 2c traits: $(grep MultiSuSiE <<< "$out")"
# this study's settings declare no binary trait since 11 Dec 2026 (D1): nothing for mrd at all
! grep -q 'MultiSuSiE mrd:' <<< "$out" \
    && ok "binary mrd (not declared since 11 Dec 2026, D1): no MultiSuSiE line for it" || bad "binary mrd: $(grep 'MultiSuSiE mrd:' <<< "$out")"
# a study that declares a binary trait (SB): the launcher says so and submits nothing for it
ob="$(cd /tmp && env "${SITE[@]}" SETTINGS_FILE="$SB" RUN_MULTISUSIE=true RUN_MRMEGA=true "$L" --dry-run 2>&1)"; rcb=$?
[[ $rcb -eq 0 ]] && has "$ob" "MultiSuSiE mrd: not run (binary trait)" && ! grep -q '\[DRY-RUN\] MultiSuSiE mrd:' <<< "$ob" \
    && has "$ob" "[DRY-RUN] MultiSuSiE mrd_level: " \
    && ok "a declared binary trait (settings with trait.mrd = binary): not run, said; mrd_level still submitted" \
    || bad "declared binary mrd: rc=$rcb $(grep 'MultiSuSiE mrd' <<< "$ob")"
has "$out" "MultiSuSiE: one plan job per survival / quantitative trait" && ok "the launch summary names STEP 2c" || bad "summary line missing"
# the finalise job waits on the plan jobs (the window arrays they submit are noted in the run record, not waited on);
# a submitted job's dry-run id is its place among the "[DRY-RUN] <label>: sbatch" lines
fdep=":$(grep '\[DRY-RUN\] run record finalise' <<< "$out" | grep -o -- '--dependency=afterany:[^ ]*' | sed 's/^--dependency=afterany://'):"
mids="$(grep '^  \[DRY-RUN\] .*: sbatch' <<< "$out" | awk '/\[DRY-RUN\] MultiSuSiE / {print "dry" NR}')"
miss=""; for j in $mids; do [[ "$fdep" == *":${j}:"* ]] || miss+=" $j"; done
[[ -n "$mids" && -z "$miss" ]] && ok "the finalise job waits on the MultiSuSiE plan jobs ($(echo $mids))" || bad "finalise does not wait on:${miss:- (no plan jobs)}"
# the script itself: a dry run with no GWAS tables (nothing to fine-map) and a setting out of its domain
out="$(cd /tmp && env "${SITE[@]}" GWAS_REPO="$C" GWAS_RESULTS="${W}/msus_results" DRY_RUN=1 bash "${C}/slurm/submit_multisusie.sh" efs 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && has "$out" "excluded: K=0 < 2" && [[ ! -e "${W}/msus_results/multisusie" ]] \
    && ok "submit_multisusie.sh without the trait's tables: K=0 < 2, exit 0, nothing written" || bad "no tables: rc=$rc $(tail -3 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" GWAS_REPO="$C" GWAS_RESULTS="${W}/msus_results" MSUS_L=0 DRY_RUN=1 bash "${C}/slurm/submit_multisusie.sh" efs 2>&1)"; rc=$?
[[ $rc -ne 0 ]] && has "$out" "MSUS_L" && ok "MSUS_L=0 refused before anything runs" || bad "MSUS_L=0: rc=$rc $(tail -3 <<< "$out")"
# the domains of the settings a typo would otherwise carry into sbatch or the fit (bin/run_record.sh RR_SWITCHES)
for v in MSUS_RHO=1 MSUS_COVERAGE=0 MSUS_HIT_P=1 MSUS_MAF=0.5 MSUS_MEM=32X MSUS_MEM=0 MSUS_TIME=4h MSUS_SURVIVAL_N=x \
         MSUS_RESIDUAL_VARIANCE=sometimes; do
    out="$(cd /tmp && env "${SITE[@]}" GWAS_REPO="$C" GWAS_RESULTS="${W}/msus_results" "$v" DRY_RUN=1 bash "${C}/slurm/submit_multisusie.sh" efs 2>&1)"; rc=$?
    [[ $rc -ne 0 ]] && has "$out" "${v%%=*}" && ok "${v} refused before anything runs" || bad "${v}: rc=$rc $(tail -3 <<< "$out")"
done
out="$(cd /tmp && env "${SITE[@]}" GWAS_REPO="$C" GWAS_RESULTS="${W}/msus_results" MSUS_MEM=4000M MSUS_TIME=1-00:00:00 \
       MSUS_SURVIVAL_N=events MSUS_RESIDUAL_VARIANCE=estimate DRY_RUN=1 bash "${C}/slurm/submit_multisusie.sh" efs 2>&1)"; rc=$?
[[ $rc -eq 0 ]] && ok "MSUS_MEM=4000M, MSUS_TIME=1-00:00:00, MSUS_SURVIVAL_N=events, MSUS_RESIDUAL_VARIANCE=estimate accepted" \
    || bad "good MultiSuSiE settings refused: rc=$rc $(tail -3 <<< "$out")"
out="$(cd /tmp && env "${SITE[@]}" GWAS_REPO="$C" bash "${C}/slurm/submit_multisusie.sh" efs nosuchstep 2>&1)"; rc=$?
[[ $rc -eq 2 ]] && has "$out" "use plan, window or merge" && ok "an unknown step is refused (exit 2)" || bad "unknown step: rc=$rc $out"
# the MultiSuSiE checks themselves (tests/test_multisusie.sh --fast), with a Python that imports MultiSuSiE: MSUS_PYTHON,
# else this machine's python3 when it has it. The Cox simulation (sim_cox.py, ~1 min) runs in the full file only.
MPY="${MSUS_PYTHON:-}"
if [[ -z "$MPY" && -n "${REAL_PYTHON3}" ]] && "${REAL_PYTHON3}" -c 'import MultiSuSiE, numba' >/dev/null 2>&1; then MPY="${REAL_PYTHON3}"; fi
if [[ -n "$MPY" ]]; then
    MW="${W}/msus"; rm -rf "${MW:?}"
    out="$(env -u GWAS_ENVS_DIR -u GWAS_SCRATCH -u FAKE_SLURM_DIR PATH="${PATH#"${C}/tests/fakes:"}" MSUS_PYTHON="$MPY" MSUS_ALLOW_SKIP=1 \
           bash "${C}/tests/test_multisusie.sh" --fast "$MW" 2>&1)"; rc=$?
    while IFS= read -r line; do
        case "$line" in "  ok   "*) ok "multisusie: ${line#  ok   }" ;; "  FAIL "*) bad "multisusie: ${line#  FAIL }" ;; "  SKIP "*) echo "  (multisusie: ${line#  SKIP } skipped)" ;; esac
    done <<< "$out"
    [[ $rc -eq 0 ]] || has "$out" "  FAIL " || bad "tests/test_multisusie.sh exited $rc without a FAIL line: $(tail -3 <<< "$out")"
    rm -rf "${MW:?}"
else
    echo "  (no Python with MultiSuSiE and numba here (set MSUS_PYTHON): tests/test_multisusie.sh skipped; run it where envs/gwas-py.yml is installed)"
fi

# ============================================================================
echo ""
echo "passed ${pass}, failed ${failn}"
[[ $failn -eq 0 ]]
