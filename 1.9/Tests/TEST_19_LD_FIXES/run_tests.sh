#!/bin/bash

# Regression tests for PLINK 1.9 --r/--r2, --blocks, and --indep... fixes; see
# check_ld.py.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.

set -euo pipefail

python3 check_ld.py "${1:+$1/}plink"
