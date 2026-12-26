#!/bin/bash

# Write failures which only surface when the output file is closed; see
# check_close.py.

set -exo pipefail

python3 check_close.py "$1/plink2" $2 $3
