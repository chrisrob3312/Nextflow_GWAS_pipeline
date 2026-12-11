#!/usr/bin/env bash
# ============================================================================
# test_tte_sims.sh: the time-to-event simulation grid runs end to end (a smoke test, about 2 minutes on 4 cores)
# ============================================================================
#   bash tests/test_tte_sims.sh [<repo>] [<scratch dir>] [<workers>]
# What it checks, in plain words:
#   1. every family (A-F) runs in --local mode with 3 replicates per cell (B: 1500 variants), and the summary step
#      writes every table (with at least one data row), every figure (PNG and PDF), SUMMARY.md and sendback_tte.tgz;
#   2. the summary lists a cell whose output is missing instead of failing;
#   3. --dry-run prints one sbatch array per family and the summary job (afterany, mail END,FAIL) and creates nothing;
#   4. a ~/gwas_site.sh without SLURM_ACCOUNT is refused with a message naming it;
#   5. a real submission (stand-in sbatch) goes on when git status fails, names a command that fails, and starts
#      again in a folder whose earlier submission stopped before its manifest.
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

# 2. a missing cell is listed, not fatal: a second run directory whose manifest has one extra cell with no output
MISS="${W}/missing_run"; mkdir -p "${MISS}"
cp "${OUT}/cells.tsv" "${MISS}/cells.tsv"
awk -F'\t' 'NR == 2 { OFS = "\t"; $2 = 999; print }' "${OUT}/cells.tsv" >> "${MISS}/cells.tsv"
ln -s "${OUT}/cells" "${MISS}/cells"
fam="$(awk -F'\t' 'NR == 2 {print $1}' "${OUT}/cells.tsv")"
if Rscript "${REPO}/tests/sim/summarise_tte_grid.R" --out "${MISS}" > "${W}/missing.log" 2>&1 \
   && grep -q "${fam}: 999" "${W}/missing.log" && awk -F'\t' 'NR > 1 && $2 == 999' "${MISS}/tables/missing_cells.tsv" | grep -q . \
   && grep -q "1 missing" "${MISS}/SUMMARY.md"; then
    ok "a cell without output is listed (screen, tables/missing_cells.tsv, SUMMARY.md) and the rest summarised"
else bad "the missing cell was not listed as expected:"; cat "${W}/missing.log"; fi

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

# 5. a real (not dry) submission, with stand-in sbatch, scontrol and git (11 Dec: two submissions on mab stopped
#    after the activate_env line with nothing printed and nothing submitted)
FB="${W}/fakebin"; mkdir -p "${FB}" "${W}/fakebin_r"
printf '#!/bin/bash\necho "$@" >> "%s/sbatch_calls.txt"; echo $(( RANDOM + 1000 ))\n' "${W}" > "${FB}/sbatch"
printf '#!/bin/bash\nexit 0\n' > "${FB}/scontrol"
GIT_REAL="$(command -v git)"
printf '#!/bin/bash\nfor a in "$@"; do [ "$a" = status ] && { echo "fatal: stand-in failure" >&2; exit 128; }; done\nexec "%s" "$@"\n' "${GIT_REAL}" > "${FB}/git"
printf '#!/bin/bash\necho "Error: stand-in R failure" >&2; exit 1\n' > "${W}/fakebin_r/Rscript"
chmod +x "${FB}"/* "${W}/fakebin_r/Rscript"
R5="${W}/real_run"
MSG="$(HOME="${FH}" PATH="${FB}:${PATH}" bash "${SUB}" --families A --out "${R5}" 2>&1)"; st=$?
if [[ ${st} -eq 0 ]] && grep -q "^Run directory: ${R5} (copying" <<< "${MSG}" && grep -q "git status failed" "${R5}/code/VERSION" \
   && [[ $(grep -c -- "--array=" "${W}/sbatch_calls.txt") -ge 1 ]]; then
    ok "a real submission goes on when git status fails (recorded in code/VERSION) and submits its arrays"
else bad "real submission with a failing git status (exit ${st}):"; echo "${MSG}"; cat "${R5}/code/VERSION" 2>&1; fi
R6="${W}/real_run_rfail"
MSG="$(HOME="${FH}" PATH="${W}/fakebin_r:${FB}:${PATH}" bash "${SUB}" --families A --out "${R6}" 2>&1)"; st=$?
if [[ ${st} -ne 0 ]] && grep -q "^STOP: submit_tte_sims.sh line [0-9]*: .*sim_tte_grid.R.* exited 1" <<< "${MSG}" && [[ ! -e "${R6}/cells.tsv" ]]; then
    ok "a command that fails is named (STOP: line, command, exit code); no cells.tsv is left behind"
else bad "a failing manifest was not named (exit ${st}):"; echo "${MSG}"; fi
MSG="$(HOME="${FH}" PATH="${FB}:${PATH}" bash "${SUB}" --families A --out "${R6}" 2>&1)"; st=$?
if [[ ${st} -eq 0 ]] && grep -q "^NOTE: .* stopped before its manifest; starting it again" <<< "${MSG}" && [[ -s "${R6}/cells.tsv" ]]; then
    ok "submitting again into a folder whose submission stopped before its manifest starts it again"
else bad "a half-made run folder was not started again (exit ${st}):"; echo "${MSG}"; fi

# 4. a missing site variable is refused, by name
grep -v SLURM_ACCOUNT "${FH}/gwas_site.sh" > "${FH}/site2"; cp "${FH}/site2" "${FH}/gwas_site.sh"
MSG="$(env -u SLURM_ACCOUNT HOME="${FH}" bash "${SUB}" --dry-run 2>&1)"; st=$?
if [[ ${st} -ne 0 ]] && grep -q "STOP: not set: SLURM_ACCOUNT" <<< "${MSG}"; then ok "a missing SLURM_ACCOUNT is refused by name"; else bad "missing SLURM_ACCOUNT not refused (exit ${st}): ${MSG}"; fi

echo "test_tte_sims passed ${pass}, failed ${failn} (outputs kept in ${W})"
[[ ${failn} -eq 0 ]]
