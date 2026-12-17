#!/bin/bash
# ============================================================================
# smoke_tests.sh: the two shared test scripts, as the smoke stage runs them
# ============================================================================
#   bash smoke_tests.sh <simstudy folder> <output folder>
# Runs tests/test_lib.R and tests/contract_test.R --self, keeps their full output in <output folder>/smoke_test_lib.txt
# and smoke_contract_self.txt, and exits non-zero if either fails.
# ============================================================================
set -euo pipefail
if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then sed -n '2,11p' "${BASH_SOURCE[0]}"; exit 0; fi
SS="${1:?simstudy folder required (see --help)}"; OUT="${2:?output folder required (see --help)}"
[[ $# -eq 2 ]] || { echo "ERROR: smoke_tests.sh takes two arguments (see --help)" >&2; exit 2; }
[[ -s "${SS}/tests/test_lib.R" && -s "${SS}/tests/contract_test.R" ]] || { echo "ERROR: ${SS}/tests has no test_lib.R / contract_test.R" >&2; exit 1; }
mkdir -p "${OUT}"
rc=0
Rscript "${SS}/tests/test_lib.R" > "${OUT}/smoke_test_lib.txt" 2>&1 || rc=$?
tail -n 3 "${OUT}/smoke_test_lib.txt"
grep -Eq '^[0-9]+ passed, [0-9]+ failed' "${OUT}/smoke_test_lib.txt" || { echo "FAILED: tests/test_lib.R did not reach its summary line (exit ${rc}); full output: ${OUT}/smoke_test_lib.txt" >&2; exit 1; }
[[ "${rc}" == 0 ]] || { echo "FAILED: tests/test_lib.R exited ${rc}:" >&2; grep -E '^FAIL' "${OUT}/smoke_test_lib.txt" >&2 || true; exit 1; }
rc=0
Rscript "${SS}/tests/contract_test.R" --self > "${OUT}/smoke_contract_self.txt" 2>&1 || rc=$?
tail -n 2 "${OUT}/smoke_contract_self.txt"
[[ "${rc}" == 0 ]] || { echo "FAILED: tests/contract_test.R --self exited ${rc}:" >&2; grep -E -A6 '^FAIL' "${OUT}/smoke_contract_self.txt" >&2 || cat "${OUT}/smoke_contract_self.txt" >&2; exit 1; }
echo "smoke tests passed"
