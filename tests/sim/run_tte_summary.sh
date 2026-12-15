#!/bin/bash
# ============================================================================
# run_tte_summary.sh: the summary job of the time-to-event simulation grid
# ============================================================================
# Started by slurm/submit_tte_sims.sh after every array task has ended (afterany: it runs even when some cells
# failed, and summarise_tte_grid.R lists the missing ones). From the run's code snapshot. TTE_OUT = the run dir;
# TTE_ACTIVATE=1 activates the gwas-r conda env first.
# ============================================================================
set -euo pipefail
: "${TTE_OUT:?TTE_OUT (the run directory) must be exported by slurm/submit_tte_sims.sh}"
CODE="${TTE_OUT}/code"
# One BLAS/OpenMP thread: the job has one core, and OpenBLAS fails to start under a small memory cap.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ "${TTE_ACTIVATE:-0}" == 1 ]]; then
    # shellcheck disable=SC1091
    source "${CODE}/bin/activate_env.sh" gwas-r
fi
# BLAS / OpenMP: one thread per R process (this task has one core), as bin/slurm_utils.sh single_threaded_math_libs
# does for the house jobs; set after the activation so nothing the env sets can override it
for v in OMP_NUM_THREADS OPENMP_NUM_THREADS MKL_NUM_THREADS OPENBLAS_NUM_THREADS GOTO_NUM_THREADS \
         BLIS_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS; do
    export "${v}=1"
done
echo "summary of ${TTE_OUT} ($(date '+%F %T'), host $(hostname))"
# cells whose task log reports an error (shown in full in the job log, so nothing is hidden)
if compgen -G "${TTE_OUT}/logs/*.err" > /dev/null; then
    for f in "${TTE_OUT}"/logs/*.err; do
        if grep -q -i "error\|killed\|cancelled\|time limit" "$f"; then echo "--- ${f} reports a problem:"; cat "$f"; fi
    done
fi
Rscript "${CODE}/tests/sim/summarise_tte_grid.R" --out "${TTE_OUT}"
echo ""
echo "SUMMARY:  ${TTE_OUT}/SUMMARY.md"
echo "SENDBACK: ${TTE_OUT}/sendback_tte.tgz"
