#!/usr/bin/env bash
# ============================================================================
# test_tte_sims.sh: the time-to-event simulation grid runs end to end (a smoke test, about 2 minutes on 4 cores)
# ============================================================================
#   bash tests/test_tte_sims.sh [<repo>] [<scratch dir>] [<workers>]
# What it checks, in plain words:
#   1. every family (A-F) runs in --local mode with 3 replicates per cell (B: one block of 4000 variants), and the
#      summary step writes every table (with at least one data row), every figure (PNG and PDF), SUMMARY.md and
#      sendback_tte.tgz; the review fixes of 11 Dec are there (C's piecewise cells at HR 2.0, the Firth estimator and
#      the per-background ml_infinite_share, the MAC gate of the B rows, the per-ancestry layered rows, the global PH
#      row in SUMMARY.md, one BLAS thread per R process, per-submission rows files, no temporary file left behind;
#      after the quick run of 11 Dec: D's row for the pipeline's own stratified analysis and the E heading);
#   2. the summary lists a cell whose output is missing, and one whose file is damaged, instead of failing;
#   3. --dry-run prints one sbatch array per family and the summary job (afterany, mail END,FAIL) and creates nothing;
#   4. a ~/gwas_site.sh without SLURM_ACCOUNT is refused with a message naming it;
#   5. with stand-in sbatch / squeue / sacctmgr / scontrol programs (no real cluster is touched): a submit limit too
#      small for the run stops it before anything is submitted; an sbatch refusal part-way stops with the queued job
#      ids and the scancel line, and no summary job; --resume is refused while a job of the run is still queued, and
#      goes ahead (with new rows files, the old ones kept) once none is;
#   6. a real submission (stand-in sbatch) goes on when git status fails, names a command that fails, starts again in a
#      folder whose earlier submission stopped before its manifest, and records the commit with a git that has no -C.
# Needs R with survival, Matrix and ggplot2. Prints "  ok ..." / "  FAIL ..." per check, then a count; exits 1 on
# any failure. The scratch directory is left in place (its path is printed) so the outputs can be looked at.
# ============================================================================
set -uo pipefail
REPO="$(cd "${1:-$(dirname "${BASH_SOURCE[0]}")/..}" && pwd)"
W="${2:-$(mktemp -d)}"; WORKERS="${3:-4}"
pass=0; failn=0
ok()  { echo "  ok   $1"; pass=$((pass + 1)); }
bad() { echo "  FAIL $1"; failn=$((failn + 1)); }
SUB="${REPO}/slurm/submit_tte_sims.sh"
OUT="${W}/smoke_run"
echo "test_tte_sims: scratch ${W}"

# 1. the smoke grid, here, then the summary (its whole output is printed: nothing is filtered away)
t0=$(date +%s)
bash "${SUB}" --smoke --local "${WORKERS}" --out "${OUT}" > "${W}/smoke.log" 2>&1
st=$?
echo "  (smoke grid + summary: $(( $(date +%s) - t0 )) s, exit ${st}; log ${W}/smoke.log)"
if [[ ${st} -eq 0 ]]; then ok "the smoke grid ran every family and the summary"; else bad "the smoke grid exited ${st}:"; cat "${W}/smoke.log"; fi
for t in bias_coverage null_calibration ph_check tractor_vs_stratified tractor_vs_stratified_bias power_survival power_mrd timings; do
    f="${OUT}/tables/${t}.tsv"
    if [[ -s "$f" ]] && (( $(wc -l < "$f") >= 2 )); then ok "tables/${t}.tsv has $(( $(wc -l < "$f") - 1 )) data rows"; else bad "tables/${t}.tsv is missing or has no data row"; fi
done
for g in A_bias_vs_events A_coverage_vs_events B_calibration_oe C_ph_rejection D_tractor_vs_stratified E_power_survival_LAT3_focal_S1 F_power_mrd_focal; do
    for ext in png pdf; do
        f="${OUT}/figures/${g}.${ext}"
        if [[ -s "$f" ]]; then ok "figures/${g}.${ext}"; else bad "figures/${g}.${ext} is missing or empty"; fi
    done
done
if grep -q "^## A\." "${OUT}/SUMMARY.md" 2>&1 && grep -q "^## F\." "${OUT}/SUMMARY.md" 2>&1 && grep -q "SMOKE TEST" "${OUT}/SUMMARY.md" 2>&1; then
    ok "SUMMARY.md has sections A to F and says it is a smoke test"
else bad "SUMMARY.md lacks a section or the smoke-test label"; fi
if listing="$(tar -tzf "${OUT}/sendback_tte.tgz" 2>&1)" && grep -q "tables/power_survival.tsv" <<< "${listing}" && grep -q "figures/" <<< "${listing}" \
   && grep -q "SUMMARY.md" <<< "${listing}" && ! grep -q "cells/" <<< "${listing}"; then
    ok "sendback_tte.tgz holds tables, figures and SUMMARY.md and no raw cell output ($(du -k "${OUT}/sendback_tte.tgz" | cut -f1) kB)"
else bad "sendback_tte.tgz: unexpected content: ${listing}"; fi
if [[ -s "${OUT}/code/tests/sim/sim_tte_grid.R" && -s "${OUT}/code/bin/tractor_model.R" && -s "${OUT}/code/VERSION" ]]; then
    ok "the run used a code snapshot under the run directory"
else bad "no code snapshot in ${OUT}/code"; fi

# 1b. the review fixes (11 Dec), each read straight from the files (the raw line is printed when a check fails)
# family C: HR 1.5 under PH, HR 2.0 in the piecewise cells (columns: 1 family, 8 hr, 12 ph)
c_bad="$(awk -F'\t' 'NR > 1 && $1 == "C" && (($12 == "PH" && $8 != 1.5) || ($12 != "PH" && $8 != 2))' "${OUT}/cells.tsv")"
c_n="$(awk -F'\t' 'NR > 1 && $1 == "C"' "${OUT}/cells.tsv" | wc -l)"
if [[ -z "${c_bad}" && ${c_n} -gt 0 ]]; then ok "family C: HR 1.5 under PH, 2.0 in the piecewise cells (${c_n} cells)"; else bad "family C hazard ratios wrong (${c_n} cells): ${c_bad}"; fi
if grep -q "Truth (AMR dose, from the cells).*early: log HR 0.693 (HR 2)" "${OUT}/SUMMARY.md" && grep -q "| global |" "${OUT}/SUMMARY.md"; then
    ok "SUMMARY.md C: truth from the cells (0.693 for HR 2) and the global cox.zph row"
else bad "SUMMARY.md C section:"; sed -n '/^## C\./,/^## D\./p' "${OUT}/SUMMARY.md"; fi
hdr="$(head -1 "${OUT}/tables/bias_coverage.tsv")"
if grep -q "ml_infinite_share" <<< "${hdr}" && grep -q "Firth coxph" "${OUT}/tables/bias_coverage.tsv" && grep -q "does not exist in a share of replicates" "${OUT}/SUMMARY.md"; then
    ok "bias_coverage.tsv has the Firth estimator and ml_infinite_share; SUMMARY.md reports it"
else bad "bias_coverage.tsv / SUMMARY.md A: header ${hdr}"; fi
if head -1 "${OUT}/tables/null_calibration.tsv" | grep -q "mac_gate" && grep -q ">= 10 (pipeline)" "${OUT}/tables/null_calibration.tsv" \
   && grep -q ">= 5 (sim_tractor.R)" "${OUT}/tables/null_calibration.tsv"; then
    ok "null_calibration.tsv: 1-df rows at the pipeline's MAC gate, joint rows labelled with sim_tractor.R's"
else bad "null_calibration.tsv lacks the mac_gate column or its values:"; head -3 "${OUT}/tables/null_calibration.tsv"; fi
if grep -q "exact Wald focal" "${OUT}/tables/power_survival.tsv" && grep -q "type I error has NOT been simulated" "${OUT}/SUMMARY.md"; then
    ok "power_survival.tsv has the per-ancestry layered rows; SUMMARY.md says the layered rule has no null simulation"
else bad "per-ancestry layered rows or the null-calibration caveat missing"; fi
# (11 Dec, after the quick run) D shows the pipeline's own stratified analysis and says which rows compare with which;
# E has its heading whether or not the N80 table can be made
if grep -q "^| stratified, meta of one-step + SE_P |" "${OUT}/SUMMARY.md" && grep -q "Compare like with like" "${OUT}/SUMMARY.md" \
   && grep -q "^## E\. Survival power$" "${OUT}/SUMMARY.md"; then
    ok "SUMMARY.md D: the pipeline's stratified row and the like-for-like note; E heading"
else bad "SUMMARY.md D / E:"; sed -n '/^## D\./,/^## F\./p' "${OUT}/SUMMARY.md"; fi
if grep -q "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1" "${OUT}"/logs/local_*.out; then ok "the cells ran with one BLAS / OpenMP thread"
else bad "BLAS threads not pinned; first log:"; head -5 "$(ls "${OUT}"/logs/local_*.out | head -1)"; fi
rows_files="$(ls "${OUT}/arrays/")"
if grep -qE '^local_[0-9]{8}_[0-9]{6}_[0-9]+\.rows$' <<< "${rows_files}"; then ok "the rows file is named per submission (${rows_files})"
else bad "rows file not named per submission: ${rows_files}"; fi
left="$(find "${OUT}/cells" -name '*.tmp*' -o -name '*.tractor*')"
if [[ -z "${left}" ]]; then ok "no temporary cell file left behind (outputs written whole, then renamed)"; else bad "temporary files left: ${left}"; fi

# 2. a missing cell and a damaged one are listed, not fatal: a second run directory whose manifest has two extra cells,
# 999 with no output and 998 whose file is cut short (the first 200 bytes of a real one). Its cells/ holds links to the
# smoke run's files, so nothing is written into the smoke run.
MISS="${W}/missing_run"; mkdir -p "${MISS}/cells"
cp "${OUT}/cells.tsv" "${MISS}/cells.tsv"
awk -F'\t' 'NR == 2 { OFS = "\t"; $2 = 999; print; $2 = 998; print }' "${OUT}/cells.tsv" >> "${MISS}/cells.tsv"
fam="$(awk -F'\t' 'NR == 2 {print $1}' "${OUT}/cells.tsv")"
for d in "${OUT}"/cells/*/; do
    b="$(basename "${d}")"; mkdir -p "${MISS}/cells/${b}"
    for f in "${d}"*.rds; do ln -s "${f}" "${MISS}/cells/${b}/"; done
done
first_rds="$(ls "${OUT}/cells/${fam}/"*.rds | head -1)"
head -c 200 "${first_rds}" > "${MISS}/cells/${fam}/${fam}_0998.rds"
if Rscript "${REPO}/tests/sim/summarise_tte_grid.R" --out "${MISS}" > "${W}/missing.log" 2>&1 \
   && grep -q "${fam}: 999" "${W}/missing.log" && grep -q "UNREADABLE" "${W}/missing.log" && grep -q "${fam}: 998 " "${W}/missing.log" \
   && awk -F'\t' 'NR > 1 && $3 == 999 && $1 == "missing"' "${MISS}/tables/missing_cells.tsv" | grep -q . \
   && awk -F'\t' 'NR > 1 && $3 == 998 && $1 ~ /^unreadable/' "${MISS}/tables/missing_cells.tsv" | grep -q . \
   && grep -q "1 missing (${fam}: 999), 1 unreadable (${fam}: 998)" "${MISS}/SUMMARY.md"; then
    ok "a cell without output and a damaged cell file are listed (screen, tables/missing_cells.tsv, SUMMARY.md) and the rest summarised"
else bad "the missing / damaged cells were not listed as expected:"; cat "${W}/missing.log"; head -8 "${MISS}/SUMMARY.md"; cat "${MISS}/tables/missing_cells.tsv"; fi

# 3. the SLURM dry run, with a stand-in ~/gwas_site.sh (HOME points at the scratch directory for this call only)
FH="${W}/fakehome"; mkdir -p "${FH}"
cat > "${FH}/gwas_site.sh" <<EOF
export SLURM_PARTITION=testpart
export SLURM_ACCOUNT=testacct
export GWAS_SCRATCH=${W}/scratch
export GWAS_ENVS_DIR=${W}/envs
export GWAS_CONDA_MODULE=
EOF
DRY="$(HOME="${FH}" bash "${SUB}" --dry-run 2>&1)"; st=$?
n_arr=$(grep -c "^\[DRY-RUN\] sbatch.*--array=" <<< "${DRY}")
if [[ ${st} -eq 0 && ${n_arr} -ge 6 ]] && grep -q -- "--dependency=afterany:dry1:dry2" <<< "${DRY}" && grep -qE -- '--mail-type=END\\?,FAIL' <<< "${DRY}" \
   && grep -q -- "--partition=testpart" <<< "${DRY}" && grep -q -- "%50" <<< "${DRY}" && [[ ! -e "${W}/scratch" ]]; then
    ok "--dry-run: ${n_arr} arrays (one per family, more if a family is split), summary afterany + mail, nothing created"
else bad "--dry-run output unexpected (exit ${st}):"; echo "${DRY}"; fi
if grep -q "tte_sims_[0-9]\{8\}_full" <<< "${DRY}"; then ok "default run directory \$GWAS_SCRATCH/tte_sims_<date>_full"; else bad "default run directory not as documented"; fi

# 4. a missing site variable is refused, by name
grep -v SLURM_ACCOUNT "${FH}/gwas_site.sh" > "${FH}/site2"; cp "${FH}/site2" "${FH}/gwas_site.sh"
MSG="$(env -u SLURM_ACCOUNT HOME="${FH}" bash "${SUB}" --dry-run 2>&1)"; st=$?
if [[ ${st} -ne 0 ]] && grep -q "STOP: not set: SLURM_ACCOUNT" <<< "${MSG}"; then ok "a missing SLURM_ACCOUNT is refused by name"; else bad "missing SLURM_ACCOUNT not refused (exit ${st}): ${MSG}"; fi

# 5. the SLURM safety checks, with stand-in programs on PATH for these calls only (nothing reaches a real cluster).
# FAKE_LIMIT: the MaxSubmitJobs sacctmgr reports; FAKE_QUEUE: the job ids squeue lists; FAKE_FAIL_AT: the sbatch call
# that is refused (0 = none). The stand-in sbatch hands out ids 9001, 9002, ... and counts its calls in FAKE_COUNTER.
FB="${W}/fakebin"; mkdir -p "${FB}"
cat > "${FB}/sacctmgr" <<'EOF'
#!/bin/bash
# FAKE_OLD_SACCTMGR: 0 knows format=MaxSubmitPU (newer Slurm); 1 knows only MaxSubmitJobsPerUser (older Slurm, as on mab
# on 11 Dec: "Unknown field 'maxsubmitpu'"); 2 knows neither. FAKE_QOS_LIMIT: the QOS's per-user submit limit.
case "${FAKE_OLD_SACCTMGR:-0}:$*" in
    *"show assoc"*) echo "${FAKE_LIMIT:-}||normal" ;;
    0:*"show qos"*"format=MaxSubmitPU") echo "${FAKE_QOS_LIMIT:-}" ;;
    1:*"show qos"*"format=MaxSubmitJobsPerUser") echo "${FAKE_QOS_LIMIT:-}" ;;
    [12]:*"show qos"*"format=MaxSubmitPU") echo " Unknown field 'maxsubmitpu'" >&2; exit 1 ;;
    2:*"show qos"*"format=MaxSubmitJobsPerUser") echo " Unknown field 'maxsubmitjobsperuser'" >&2; exit 1 ;;
    *) echo "fake sacctmgr: unexpected call: $*" >&2; exit 1 ;;
esac
EOF
cat > "${FB}/squeue" <<'EOF'
#!/bin/bash
[[ -n "${FAKE_QUEUE:-}" ]] && tr ' ' '\n' <<< "${FAKE_QUEUE}"
exit 0
EOF
cat > "${FB}/scontrol" <<'EOF'
#!/bin/bash
case "$*" in
    "show config") echo "MaxArraySize            = 1001" ;;
    "show partition"*) echo "PartitionName=testpart AllowGroups=ALL QoS=N/A State=UP" ;;
    *) echo "fake scontrol: unexpected call: $*" >&2; exit 1 ;;
esac
EOF
cat > "${FB}/sbatch" <<'EOF'
#!/bin/bash
n=0; [[ -f "${FAKE_COUNTER}" ]] && n="$(cat "${FAKE_COUNTER}")"; n=$(( n + 1 )); echo "${n}" > "${FAKE_COUNTER}"
echo "$*" >> "${FAKE_COUNTER}.args"
if [[ "${FAKE_FAIL_AT:-0}" == "${n}" ]]; then echo "sbatch: error: QOSMaxSubmitJobPerUserLimit (fake refusal)" >&2; exit 1; fi
echo $(( 9000 + n ))
EOF
chmod +x "${FB}"/*
export FAKE_COUNTER="${W}/fake_sbatch_calls"
sub_fake() { PATH="${FB}:${PATH}" HOME="${FH2}" bash "${SUB}" "$@" 2>&1; }
FH2="${W}/fakehome2"; mkdir -p "${FH2}"
printf 'export SLURM_PARTITION=testpart\nexport SLURM_ACCOUNT=testacct\nexport GWAS_SCRATCH=%s\nexport GWAS_ENVS_DIR=%s\nexport GWAS_CONDA_MODULE=\n' \
    "${W}/scratch2" "${W}/envs" > "${FH2}/gwas_site.sh"

# 5a. limit 20 < the smoke grid's 24 tasks + 1: stopped before anything is submitted or created
MSG="$(FAKE_LIMIT=20 FAKE_QUEUE="" FAKE_FAIL_AT=0 sub_fake --smoke --out "${W}/fake_small")"; st=$?
if [[ ${st} -ne 0 ]] && grep -q "STOP: this run would queue 25 jobs, more than the 20" <<< "${MSG}" && grep -q -- "--max-tasks 19" <<< "${MSG}" \
   && [[ ! -f "${FAKE_COUNTER}" && ! -e "${W}/fake_small" ]]; then
    ok "a submit limit too small for the run stops it before any sbatch and before the run directory is made (suggests --max-tasks)"
else bad "submit limit not enforced (exit ${st}):"; echo "${MSG}"; fi

# 5b. sbatch refuses its 3rd call: stop there, list the 2 queued arrays and the scancel line, no summary job
FR="${W}/fake_run"
MSG="$(FAKE_LIMIT=1000 FAKE_QUEUE="" FAKE_FAIL_AT=3 sub_fake --smoke --out "${FR}")"; st=$?
if [[ ${st} -ne 0 ]] && grep -q "STOP: sbatch refused the array of family C" <<< "${MSG}" && grep -q "scancel 9001 9002" <<< "${MSG}" \
   && [[ "$(awk '{print $1}' "${FR}/JOBS" | paste -sd' ' -)" == "9001 9002" ]] && ! grep -q "tte_summary" "${FR}/JOBS"; then
    ok "an sbatch refusal part-way stops with the queued ids (JOBS: 9001 9002) and the scancel line, no summary job"
else bad "sbatch refusal not handled (exit ${st}):"; echo "${MSG}"; cat "${FR}/JOBS"; fi

# 5c. --resume while 9002 is still queued: refused
MSG="$(FAKE_LIMIT=1000 FAKE_QUEUE="9002 12345" FAKE_FAIL_AT=0 sub_fake --resume --out "${FR}")"; st=$?
if [[ ${st} -ne 0 ]] && grep -q "jobs of this run are still queued or running: 9002" <<< "${MSG}" && ! grep -q "12345" <<< "${MSG}"; then
    ok "--resume is refused while a job of the run (9002) is still queued (another user job, 12345, is not counted)"
else bad "--resume not refused (exit ${st}):"; echo "${MSG}"; fi

# 5d. --resume once nothing is queued: submits every family (no cell has output) and the summary afterany; the earlier
# submission's rows files are kept, the new ones carry their own stamp
n_rows_before=$(ls "${FR}/arrays" | wc -l)
MSG="$(FAKE_LIMIT=1000 FAKE_QUEUE="" FAKE_FAIL_AT=0 sub_fake --resume --out "${FR}")"; st=$?
n_rows_after=$(ls "${FR}/arrays" | wc -l)
# (sbatch calls so far: 9001, 9002, the refused 3rd; now the 6 arrays are 9004-9009 and the summary 9010. The refused
# call's rows file was written before sbatch ran, so 3 rows files before, 3 + 6 after.)
if [[ ${st} -eq 0 ]] && grep -q "Summary job:   9010" <<< "${MSG}" && grep -q "^9010 tte_summary" "${FR}/JOBS" \
   && grep -q -- "--dependency=afterany:9004:9005:9006:9007:9008:9009" <<< "$(cat "${FAKE_COUNTER}.args" 2>&1)" \
   && [[ ${n_rows_before} -eq 3 && ${n_rows_after} -eq 9 ]]; then
    ok "--resume with nothing queued submits the 6 arrays and the summary; rows files ${n_rows_before} -> ${n_rows_after} (old ones kept)"
else bad "--resume after the jobs ended (exit ${st}; rows files ${n_rows_before} -> ${n_rows_after}):"; echo "${MSG}"; ls "${FR}/arrays"; fi

# 5e. an older sacctmgr that knows only MaxSubmitJobsPerUser (mab, 11 Dec: "Unknown field 'maxsubmitpu'" stopped both
# submissions): the QOS limit (20) is still read under the older name, and enforced
MSG="$(FAKE_OLD_SACCTMGR=1 FAKE_QOS_LIMIT=20 FAKE_LIMIT= FAKE_QUEUE="" FAKE_FAIL_AT=0 sub_fake --smoke --out "${W}/fake_oldqos")"; st=$?
if [[ ${st} -ne 0 ]] && grep -q "NOTE: this sacctmgr does not know the field MaxSubmitPU" <<< "${MSG}" \
   && grep -q "STOP: this run would queue 25 jobs, more than the 20" <<< "${MSG}" && ! grep -q "could not read the submit limit" <<< "${MSG}" \
   && [[ ! -e "${W}/fake_oldqos" ]]; then
    ok "an older sacctmgr (no MaxSubmitPU field): the QOS limit is read as MaxSubmitJobsPerUser and enforced"
else bad "older sacctmgr (exit ${st}):"; echo "${MSG}"; fi

# 5f. a sacctmgr that knows neither name: said by name, and the run goes on under the account limit
n_calls_before=$(head -n 1 "${FAKE_COUNTER}")
MSG="$(FAKE_OLD_SACCTMGR=2 FAKE_QOS_LIMIT=20 FAKE_LIMIT=1000 FAKE_QUEUE="" FAKE_FAIL_AT=0 sub_fake --smoke --out "${W}/fake_noqos")"; st=$?
n_calls_after=$(head -n 1 "${FAKE_COUNTER}")
if [[ ${st} -eq 0 ]] && grep -q "NOTE: the per-user submit limit of QOS normal was not checked" <<< "${MSG}" \
   && grep -q "^Submit limit: 1000 jobs per user" <<< "${MSG}" && grep -q "Summary job:" <<< "${MSG}" && (( n_calls_after > n_calls_before )); then
    ok "a sacctmgr that knows neither field name: the QOS limit is said to be unchecked, and the run is submitted under the account limit"
else bad "sacctmgr without either field (exit ${st}):"; echo "${MSG}"; fi

# 6. a real (not dry) submission, with stand-in sbatch, scontrol and git (11 Dec: two submissions on mab stopped
#    after the activate_env line with nothing printed and nothing submitted)
FB6="${W}/fakebin6"; mkdir -p "${FB6}" "${W}/fakebin_r"
# its own home: section 4 took SLURM_ACCOUNT out of the first one, and section 5's stand-ins stay in their own folder
FH6="${W}/fakehome6"; mkdir -p "${FH6}"
printf 'export SLURM_PARTITION=testpart\nexport SLURM_ACCOUNT=testacct\nexport GWAS_SCRATCH=%s\nexport GWAS_ENVS_DIR=%s\nexport GWAS_CONDA_MODULE=\n' \
    "${W}/scratch6" "${W}/envs" > "${FH6}/gwas_site.sh"
printf '#!/bin/bash\necho "$@" >> "%s/sbatch_calls.txt"; echo $(( RANDOM + 1000 ))\n' "${W}" > "${FB6}/sbatch"
printf '#!/bin/bash\nexit 0\n' > "${FB6}/scontrol"
GIT_REAL="$(command -v git)"
printf '#!/bin/bash\nfor a in "$@"; do [ "$a" = status ] && { echo "fatal: stand-in failure" >&2; exit 128; }; done\nexec "%s" "$@"\n' "${GIT_REAL}" > "${FB6}/git"
printf '#!/bin/bash\necho "Error: stand-in R failure" >&2; exit 1\n' > "${W}/fakebin_r/Rscript"
chmod +x "${FB6}"/* "${W}/fakebin_r/Rscript"
R5="${W}/real_run"
MSG="$(HOME="${FH6}" PATH="${FB6}:${PATH}" bash "${SUB}" --families A --out "${R5}" 2>&1)"; st=$?
if [[ ${st} -eq 0 ]] && grep -q "^Run directory: ${R5} (copying" <<< "${MSG}" && grep -q "git status failed" "${R5}/code/VERSION" \
   && [[ $(grep -c -- "--array=" "${W}/sbatch_calls.txt") -ge 1 ]]; then
    ok "a real submission goes on when git status fails (recorded in code/VERSION) and submits its arrays"
else bad "real submission with a failing git status (exit ${st}):"; echo "${MSG}"; cat "${R5}/code/VERSION" 2>&1; fi
R6="${W}/real_run_rfail"
MSG="$(HOME="${FH6}" PATH="${W}/fakebin_r:${FB6}:${PATH}" bash "${SUB}" --families A --out "${R6}" 2>&1)"; st=$?
if [[ ${st} -ne 0 ]] && grep -q "^STOP: submit_tte_sims.sh line [0-9]*: .*sim_tte_grid.R.* exited 1" <<< "${MSG}" && [[ ! -e "${R6}/cells.tsv" ]]; then
    ok "a command that fails is named (STOP: line, command, exit code); no cells.tsv is left behind"
else bad "a failing manifest was not named (exit ${st}):"; echo "${MSG}"; fi
# a folder left by a submission that stopped after copying its code but before its manifest (since the merge of 11 Dec
# the manifest above fails before anything is created, so the half-made folder is made here by hand)
mkdir -p "${R6}/code/tests"; : > "${R6}/cells.tsv.tmp"
MSG="$(HOME="${FH6}" PATH="${FB6}:${PATH}" bash "${SUB}" --families A --out "${R6}" 2>&1)"; st=$?
if [[ ${st} -eq 0 ]] && grep -q "^NOTE: .* stopped before its manifest; starting it again" <<< "${MSG}" && [[ -s "${R6}/cells.tsv" ]]; then
    ok "submitting again into a folder whose submission stopped before its manifest starts it again"
else bad "a half-made run folder was not started again (exit ${st}):"; echo "${MSG}"; fi

# a git older than 1.8.5, which has no -C (mab's system git, 11 Dec: code/VERSION held "Unknown option: -C"): the commit
# is still recorded, and no false STOP line is printed by a run that goes on
FBO="${W}/fakebin_oldgit"; mkdir -p "${FBO}"
cp "${FB6}/sbatch" "${FB6}/scontrol" "${FBO}/"
printf '#!/bin/bash\n[ "$1" = -C ] && { echo "Unknown option: -C" >&2; exit 129; }\nexec "%s" "$@"\n' "${GIT_REAL}" > "${FBO}/git"
chmod +x "${FBO}"/*
R7="${W}/real_run_oldgit"
MSG="$(HOME="${FH6}" PATH="${FBO}:${PATH}" bash "${SUB}" --families A --out "${R7}" 2>&1)"; st=$?
if [[ ${st} -eq 0 ]] && head -n 1 "${R7}/code/VERSION" | grep -qE '^commit [0-9a-f]{40} on branch ' && ! grep -q 'Unknown option' "${R7}/code/VERSION" \
   && ! grep -q '^STOP' <<< "${MSG}"; then
    ok "a git without -C (older than 1.8.5): code/VERSION still records the commit, and no false STOP line"
else bad "old git (exit ${st}):"; echo "${MSG}"; cat "${R7}/code/VERSION" 2>&1; fi

echo "test_tte_sims passed ${pass}, failed ${failn} (outputs kept in ${W})"
[[ ${failn} -eq 0 ]]
