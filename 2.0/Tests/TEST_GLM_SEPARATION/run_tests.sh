#!/bin/bash

# --glm logistic regression with (quasi-)complete separation that isn't visible
# from the allele dosages alone; see check_separation.py.

set -exo pipefail

python3 check_separation.py "$1/plink2" $2 $3
