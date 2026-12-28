#!/bin/bash

# Regression tests for PLINK 1.9 --vcf/--bcf import fixes; see check_vcf.py.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.

set -euo pipefail

python3 check_vcf.py "${1:+$1/}plink"
