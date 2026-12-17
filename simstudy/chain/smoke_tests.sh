#!/bin/bash
# ============================================================================
# smoke_tests.sh: the two shared test scripts, as the smoke stage runs them
# ============================================================================
#   bash smoke_tests.sh <simstudy folder> <output folder>
# Runs tests/test_lib.R and tests/contract_test.R --self, keeps their full output in <output folder>/smoke_test_lib.txt
# and smoke_contract_self.txt, and exits non-zero if either fails.
# One known exception, said aloud every time: tests/test_lib.R holds a check named "real registry before the builders"
# that asserts the engine is NOT yet implemented. It passes on the bare skeleton and fails as soon as engine/engine.R
# exists, which is the normal state of a working study. That single FAIL line is tolerated here (and counted in the
# output); any other FAIL line, a crash, or a missing "N passed, M failed" line fails the smoke stage.
# ============================================================================
set -euo pipefail
if [[ "${1:-}" == "-h" || "${1:-}" == "--help" ]]; then sed -n '2,11p' "${BASH_SOURCE[0]}"; exit 0; fi
SS="${1:?simstudy folder required (see --help)}"; OUT="${2:?output folder required (see --help)}"
[[ $# -eq 2 ]] || { echo "ERROR: smoke_tests.sh takes two arguments (see --help)" >&2; exit 2; }
[[ -s "${SS}/tests/test_lib.R" && -s "${SS}/tests/contract_test.R" ]] || { echo "ERROR: ${SS}/tests has no test_lib.R / contract_test.R" >&2; exit 1; }
mkdir -p "${OUT}"
KNOWN='real registry before the builders'
rc=0
Rscript "${SS}/tests/test_lib.R" > "${OUT}/smoke_test_lib.txt" 2>&1 || rc=$?
tail -n 3 "${OUT}/smoke_test_lib.txt"
grep -Eq '^[0-9]+ passed, [0-9]+ failed' "${OUT}/smoke_test_lib.txt" || { echo "FAILED: tests/test_lib.R did not reach its summary line (exit ${rc}); full output: ${OUT}/smoke_test_lib.txt" >&2; exit 1; }
other="$(grep -E '^FAIL' "${OUT}/smoke_test_lib.txt" | grep -vc "${KNOWN}" || true)"
known="$(grep -E '^FAIL' "${OUT}/smoke_test_lib.txt" | grep -c "${KNOWN}" || true)"
if [[ "${other}" != 0 ]]; then
    echo "FAILED: tests/test_lib.R has ${other} failing check(s):" >&2; grep -E '^FAIL' "${OUT}/smoke_test_lib.txt" | grep -v "${KNOWN}" >&2; exit 1
fi
if [[ "${known}" != 0 ]]; then
    echo "NOTE: tests/test_lib.R exit ${rc}: its ONE failing check is \"${KNOWN}\", which asserts that the engine is not built yet; tolerated (see chain/smoke_tests.sh)"
elif [[ "${rc}" != 0 ]]; then
    echo "FAILED: tests/test_lib.R exited ${rc} without a FAIL line; full output: ${OUT}/smoke_test_lib.txt" >&2; exit 1
fi
rc=0
Rscript "${SS}/tests/contract_test.R" --self > "${OUT}/smoke_contract_self.txt" 2>&1 || rc=$?
tail -n 2 "${OUT}/smoke_contract_self.txt"
[[ "${rc}" == 0 ]] || { echo "FAILED: tests/contract_test.R --self exited ${rc}:" >&2; grep -E -A6 '^FAIL' "${OUT}/smoke_contract_self.txt" >&2 || cat "${OUT}/smoke_contract_self.txt" >&2; exit 1; }
echo "smoke tests passed"
