#!/bin/bash

# Regression tests for PLINK 1.9 association, family-based and epistasis test
# fixes; see check_assoc.py.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.

set -euo pipefail

python3 check_assoc.py "${1:+$1/}plink"
