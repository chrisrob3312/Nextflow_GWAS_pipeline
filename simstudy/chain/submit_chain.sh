#!/bin/bash
# submit_chain.sh: another name for submit.sh (the name used in the task description; INTERFACES.md calls it submit.sh).
# Every option is passed on unchanged; see: bash simstudy/chain/submit.sh --help
set -euo pipefail
exec bash "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/submit.sh" "$@"
