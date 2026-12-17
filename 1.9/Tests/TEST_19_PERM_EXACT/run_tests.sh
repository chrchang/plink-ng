#!/bin/bash

# Permutation p-values on tiny datasets whose exact permutation distributions
# were enumerated offline (all label assignments; ties count half toward
# EMP1).  Each check failed before its fix.  With 20000 permutations the Monte Carlo
# standard error is below 0.0036, and each accepted range spans at least 3.5
# standard errors on each side of the exact value.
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
perm_run() {
    plink "$@" --allow-no-sex --seed 1 --threads 1 > /dev/null 2>&1
}
# in_range {file} {variant ID} {column} {lo} {hi}: the variant's value in
# that column (counted from the end of the row when negative) lies in
# [lo, hi].
in_range() {
    test -s "$1" && awk -v id="$2" -v col="$3" -v lo="$4" -v hi="$5" '
        $2 == id {
            v = (col < 0)? $(NF + 1 + col) : $col
            found = 1
            if (v == "NA" || v + 0 < lo || v + 0 > hi) {
                bad = 1
            }
        }
        END { exit bad || !found }' "$1"
}
# is_na {file} {variant ID} {column}
is_na() {
    test -s "$1" && awk -v id="$2" -v col="$3" '
        $2 == id { found = 1; v = (col < 0)? $(NF + 1 + col) : $col; if (v != "NA") bad = 1 }
        END { exit bad || !found }' "$1"
}

# --assoc on a quantitative trait: a phenotype constant among the genotyped
# samples was reported as an infinite R2 with a tiny empirical p-value.
# qt_data {name} {genotype codes, 0/1/2 = A1 count, - = missing} {phenotypes}
qt_data() {
    local name="$1"
    local -a gs=($2)
    local -a ys=($3)
    local i
    : > "tmp_$name.ped"
    for ((i = 0; i < ${#gs[@]}; i++)); do
        case "${gs[$i]}" in
            0) gt="C C" ;;
            1) gt="A C" ;;
            2) gt="A A" ;;
            *) gt="0 0" ;;
        esac
        echo "F$i I 0 0 1 ${ys[$i]} $gt" >> "tmp_$name.ped"
    done
    echo "1 v1 0 1000" > "tmp_$name.map"
}
qt_data constobs "0 0 1 1 2 -" "3 3 3 3 3 20"
perm_run --file tmp_constobs --assoc mperm=1000 --out tmp_constobs
perm_run --file tmp_constobs --assoc perm --out tmp_constobs_a
is_na tmp_constobs.qassoc v1 -1 && is_na tmp_constobs.qassoc v1 -3 &&
    is_na tmp_constobs.qassoc.mperm v1 3 && is_na tmp_constobs.qassoc.mperm v1 4 &&
    is_na tmp_constobs_a.qassoc.perm v1 3
check "--assoc qt constant observed phenotype is NA" $?
# Same with the Lin statistic.
perm_run --file tmp_constobs --assoc lin mperm=1000 --out tmp_constobs_l
perm_run --file tmp_constobs --assoc lin perm --out tmp_constobs_la
is_na tmp_constobs_l.qassoc v1 -1 && is_na tmp_constobs_l.qassoc.mperm v1 3 &&
    is_na tmp_constobs_l.qassoc.mperm v1 4 && is_na tmp_constobs_la.qassoc.perm v1 3
check "--assoc lin constant observed phenotype is NA" $?
# The genotyped samples' phenotypes are all 0; subtracting the ungenotyped
# samples' squared phenotypes from the total leaves a tiny positive residue.
qt_data constzero "0 0 1 1 2 - -" "0 0 0 0 0 3 3.3"
perm_run --file tmp_constzero --assoc mperm=1000 --out tmp_constzero
is_na tmp_constzero.qassoc v1 -1 && is_na tmp_constzero.qassoc.mperm v1 3
check "--assoc qt constant phenotype despite rounding residue is NA" $?

# --model --cell: the genotypic, dominant and recessive tests apply the cell
# count rule to each permuted table (as PLINK 1.07 does), and max(T) includes
# the permutations of a variant whose observed table fails it.  v1's observed
# table has an empty cell; A is the minor allele of both variants.
awk 'BEGIN {
    split("2 2 2 1 1 1 1 1 1 1 1 1 0 0 0 0", v1, " ")
    split("2 2 2 1 1 0 0 0 2 1 1 1 0 0 0 0", v2, " ")
    gt[2] = "A A"; gt[1] = "A C"; gt[0] = "C C"
    for (i = 1; i <= 16; i++) {
        print "F" i, "I", 0, 0, 1, (i <= 8)? 2 : 1, gt[v1[i]], gt[v2[i]] > "tmp_mc.ped"
    }
    print "1 v1 0 1000\n1 v2 0 2000" > "tmp_mc.map"
}'
mc_ok=0
# exact v2 EMP2 (max(T)): genotypic 0.7350, dominant 0.9122, recessive 0.4786
for spec in "gen 0.718 0.752" "dom 0.9 0.925" "rec 0.461 0.496"; do
    set -- $spec
    perm_run --file tmp_mc --cell 1 --model mperm=20000 --model-$1 --out tmp_mc_$1
    is_na tmp_mc_$1.model.$1.mperm v1 3 && in_range tmp_mc_$1.model.$1.mperm v2 4 $2 $3 || mc_ok=1
done
check "--model genotypic/dominant/recessive max(T) with --cell" $mc_ok
# best of allelic/dominant/recessive; exact v2 EMP1 0.4920 (adaptive and
# max(T)), EMP2 0.8152
perm_run --file tmp_mc --cell 1 --model mperm=20000 --out tmp_mc_best
perm_run --file tmp_mc --cell 1 --model perm --aperm 19998 20000 1e-300 --out tmp_mc_besta
in_range tmp_mc_best.model.best.mperm v2 3 0.479 0.505 &&
    in_range tmp_mc_best.model.best.mperm v2 4 0.8 0.83 &&
    in_range tmp_mc_besta.model.best.perm v2 3 0.479 0.505
check "--model best-of max(T)/adaptive with --cell" $?
# Set-based dominant/recessive tests: a one-variant set isolates v2.  Exact
# EMP1 0.5765 (dominant), 0.2393 (recessive).  (Dominant set tests also
# used to use recessive coding.)
echo -e "One\nv2\nEND" > tmp_mc.set
ms_ok=0
for spec in "dom 0.564 0.589" "rec 0.227 0.252"; do
    set -- $spec
    perm_run --file tmp_mc --cell 1 --model $1 set-test mperm=20000 --set tmp_mc.set --set-p 0.99 --out tmp_mcs_$1
    test -s tmp_mcs_$1.model.$1.set.mperm &&
        awk -v lo=$2 -v hi=$3 '$1 == "One" { found = 1; if (($5 < lo) || ($5 > hi)) bad = 1 } END { exit bad || !found }' tmp_mcs_$1.model.$1.set.mperm || ms_ok=1
done
check "--model dominant/recessive set test with --cell" $ms_ok

# Fisher's exact test: an observed p-value that underflows to 0 had its tied
# permutations counted as less extreme.  --within clusters equal to the
# phenotype make every permutation reproduce the observed table, so EMP1 is
# 1002/2002 (ties count half) and EMP2 is 1.
awk 'BEGIN {
    for (i = 0; i < 600; i++) {
        case_ = (i < 300)
        print "F" i, "I", 0, 0, 1, case_? 2 : 1, case_? "A A" : "C C", (i % 2)? "A C" : "A A" > "tmp_fu.ped"
        print "F" i, "I", case_? "K1" : "K2" > "tmp_fu.clst"
    }
    print "1 v1 0 1000\n1 v2 0 2000" > "tmp_fu.map"
}'
fu_ok=0
perm_run --file tmp_fu --within tmp_fu.clst --assoc fisher mperm=1000 --out tmp_fu_am
in_range tmp_fu_am.assoc.fisher.mperm v1 3 0.5 0.501 && in_range tmp_fu_am.assoc.fisher.mperm v1 4 1 1 || fu_ok=1
perm_run --file tmp_fu --within tmp_fu.clst --model fisher mperm=1000 --out tmp_fu_mm
in_range tmp_fu_mm.model.best.fisher.mperm v1 3 0.5 0.501 && in_range tmp_fu_mm.model.best.fisher.mperm v1 4 1 1 || fu_ok=1
perm_run --file tmp_fu --within tmp_fu.clst --assoc fisher perm --aperm 998 1000 1e-300 --out tmp_fu_aa
in_range tmp_fu_aa.assoc.fisher.perm v1 3 0.5 0.501 || fu_ok=1
perm_run --file tmp_fu --within tmp_fu.clst --model fisher perm --aperm 998 1000 1e-300 --out tmp_fu_ma
in_range tmp_fu_ma.model.best.fisher.perm v1 3 0.5 0.501 || fu_ok=1
check "Fisher permutation ties with an underflowed observed p-value" $fu_ok

# Same for --test-missing, with unequal case and control counts: all 1100
# cases' calls missing, all 900 controls' present (p = 1/C(2000, 900), which
# underflows).  --mperm-save-all bypasses the precomputed bounds, so it
# provides a reference.
awk 'BEGIN {
    for (i = 0; i < 2000; i++) {
        case_ = (i < 1100)
        print "F" i, "I", 0, 0, 1, case_? 2 : 1, case_? "0 0" : "A A" > "tmp_tm.ped"
        print "F" i, "I", case_? "K1" : "K2" > "tmp_tm.clst"
    }
    print "1 v1 0 1000" > "tmp_tm.map"
}'
perm_run --file tmp_tm --within tmp_tm.clst --test-missing mperm=1000 --out tmp_tm_m
perm_run --file tmp_tm --within tmp_tm.clst --test-missing mperm=1000 --mperm-save-all --out tmp_tm_d
perm_run --file tmp_tm --within tmp_tm.clst --test-missing perm --aperm 998 1000 1e-300 --out tmp_tm_a
in_range tmp_tm_m.missing.mperm v1 3 0.5 0.501 && in_range tmp_tm_m.missing.mperm v1 4 1 1 &&
    in_range tmp_tm_d.missing.mperm v1 3 0.5 0.501 && in_range tmp_tm_d.missing.mperm v1 4 1 1 &&
    in_range tmp_tm_a.missing.perm v1 3 0.5 0.501
check "--test-missing permutation ties with an underflowed observed p-value" $?

exit $failed
