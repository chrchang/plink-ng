#!/bin/bash

# LD-pruning fixes.
# - --indep-pairphase cleared bits past the end of its per-window
#   missing-call bitarray once the window could hold more than 256 variants,
#   zeroing the genotype totals of the first variants in the window.  With a
#   kb window, the window capacity depends on the densest chromosome, so
#   adding a dense chromosome changed another chromosome's pruning.
# - A step larger than a variant-count window overran the window buffers; it
#   is now an error, as in plink2.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.

set -uo pipefail

plink19="${1:+$1/}plink"
plink() {
    command "$plink19" "$@"
}

failed=0
check() {
    if [[ "$2" -eq 0 ]]; then
        echo "ok: $1"
    else
        echo "FAILED: $1"
        failed=1
    fi
}

# 200 founders; chromosome 1 has at most 201 variants in a 200 kb window,
# chromosome 2 has 401.
awk -v n=200 -v n1=600 -v n2=600 -v seed=1 -v prefix=tmp_ld -f make_data.awk
plink --file tmp_ld --make-bed --out tmp_ld > /dev/null 2>&1

# Chromosome 1's pruning must not depend on whether chromosome 2 is loaded.
plink --bfile tmp_ld --indep-pairphase 200 kb 1 0.1 --out tmp_both > /dev/null 2>&1
plink --bfile tmp_ld --chr 1 --indep-pairphase 200 kb 1 0.1 --out tmp_c1 > /dev/null 2>&1
cmp -s <(awk '$1 ~ /^snp/ && substr($1, 4) + 0 <= 600' tmp_both.prune.in) tmp_c1.prune.in && \
    [[ -s tmp_c1.prune.in ]]
check "--indep-pairphase kb window: chr1 pruning independent of chr2" $?

# Variant-count windows: the corrupted totals were only used for variants
# with no missing calls.  Adding a founder with no calls removes that fast
# path but must not change the result.  Windows of 300 and 500 variants
# exercise both the 512-bit and 1024-bit bitarray allocations.
awk 'NR == 1 { printf "fx ix 0 0 0 -9"; for (i = 7; i <= NF; ++i) printf " 0"; print "" }' tmp_ld.ped | \
    cat tmp_ld.ped - > tmp_miss.ped
cp tmp_ld.map tmp_miss.map
plink --file tmp_miss --chr 1 --make-bed --out tmp_miss > /dev/null 2>&1
plink --bfile tmp_ld --chr 1 --make-bed --out tmp_ld1 > /dev/null 2>&1
pp_ok=0
for w in 300 500; do
    plink --bfile tmp_ld1 --indep-pairphase $w 1 0.2 --out tmp_w${w}_full > /dev/null 2>&1 || pp_ok=1
    plink --bfile tmp_miss --indep-pairphase $w 1 0.2 --out tmp_w${w}_miss > /dev/null 2>&1 || pp_ok=1
    cmp -s tmp_w${w}_full.prune.in tmp_w${w}_miss.prune.in && [[ -s tmp_w${w}_full.prune.in ]] || pp_ok=1
done
check "--indep-pairphase variant-count windows > 256: unaffected by an all-missing founder" $pp_ok

# A step larger than a variant-count window is an error for all three
# commands; a step equal to the window still works.
st_ok=0
for args in "--indep-pairwise 5 100 0.5" "--indep-pairphase 5 100 0.5" "--indep 5 100 2"; do
    plink --bfile tmp_ld $args --out tmp_step > /dev/null 2>&1
    rc=$?
    if [[ $rc -ne 5 ]]; then
        echo "$args: exit code $rc"
        st_ok=1
    fi
    grep -q "step size cannot be larger than window size" tmp_step.log || st_ok=1
done
plink --bfile tmp_ld --indep-pairwise 50 50 0.5 --out tmp_eq > /dev/null 2>&1 && [[ -s tmp_eq.prune.in ]] || st_ok=1
plink --bfile tmp_ld --indep-pairwise 50kb 100 0.5 --out tmp_kb > /dev/null 2>&1 && [[ -s tmp_kb.prune.in ]] || st_ok=1
check "step larger than window is rejected" $st_ok

exit $failed
