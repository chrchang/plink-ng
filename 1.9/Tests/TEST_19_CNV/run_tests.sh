#!/bin/bash

# Segmental CNV analysis (--cfile/--cnv-list): --cnv-write, --cnv-make-map,
# the segment filters, --cnv-indiv-perm, --cnv-test, and --cnv-test-region.
#
# Permutation p-values are checked against the exact permutation
# distribution, which exact_emp.awk computes by enumerating every relabeling
# of small datasets (within clusters for --within), recomputing every
# statistic from the input files.  Then the deterministic reports are compared
# against PLINK 1.07, the only other implementation, when it is available.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.  The PLINK 1.07 binary is taken from $PLINK107,
# defaulting to the build in the repository's 1.07/ directory; the checks
# that need it are skipped if it isn't there.

set -uo pipefail

plink19="${1:+$1/}plink"
plink() {
    command "$plink19" "$@"
}
plink107="${PLINK107:-../../../1.07/plink}"

failed=0
check() {
    if [[ "$2" -eq 0 ]]; then
        echo "ok: $1"
    else
        echo "FAILED: $1"
        failed=1
    fi
}

exact() {
    # exact <mode> <sided> <window bp> <prefix> <genes> <clst> <.mperm> <n>
    awk -v mode="$1" -v sided="$2" -v window="$3" -v fam="$4.fam" -v cnv="$4.cnv" -v map="$4.cnv.map" -v genes="$5" -v clst="$6" -v mperm="$7" -v nperm="$8" -v z=4.5 -f exact_emp.awk
}

n=20000

# Exact permutation checks, case/control: 10 samples (252 relabelings).
awk -v n=10 -v max_seg=3 -v qt=0 -v miss=0 -v gene_ct=6 -v seed=11 -v prefix=tmp_small -f make_cnv.awk
plink --cfile tmp_small --cnv-make-map --out tmp_small > /dev/null

plink --cfile tmp_small --cnv-test $n --seed 1 --out tmp_pos > /dev/null
exact pos 1 0 tmp_small "" "" tmp_pos.cnv.summary.mperm $n
check "--cnv-test EMP1/EMP2 match the exact permutation distribution" $?

plink --cfile tmp_small --cnv-test 2sided $n --cnv-test-window 3 --seed 2 --out tmp_pos2 > /dev/null
exact pos 2 3000 tmp_small "" "" tmp_pos2.cnv.summary.mperm $n
check "--cnv-test 2sided + --cnv-test-window EMP1/EMP2 are exact" $?

plink --cfile tmp_small --cnv-test-region $n --cnv-count tmp_small.genes --seed 3 --out tmp_reg > /dev/null
exact region 1 0 tmp_small tmp_small.genes "" tmp_reg.cnv.regional.summary.mperm $n
check "--cnv-test-region EMP1/EMP2 are exact" $?

plink --cfile tmp_small --cnv-indiv-perm $n --cnv-count tmp_small.genes --seed 4 --out tmp_bd > /dev/null
exact burden 1 0 tmp_small tmp_small.genes "" tmp_bd.cnv.grp.summary.mperm $n
check "--cnv-indiv-perm EMP1 is exact" $?

plink --cfile tmp_small --cnv-indiv-perm $n --cnv-test-2sided --seed 5 --out tmp_bd2 > /dev/null
exact burden 2 0 tmp_small "" "" tmp_bd2.cnv.grp.summary.mperm $n
check "--cnv-indiv-perm + --cnv-test-2sided (no --cnv-count) EMP1 is exact" $?

# Within-cluster permutation: 14 samples in two clusters of 7, plus a
# cluster-file entry for a sample that isn't in the .fam.
awk -v n=14 -v max_seg=3 -v qt=0 -v miss=0 -v gene_ct=6 -v seed=31 -v prefix=tmp_clu -f make_cnv.awk
plink --cfile tmp_clu --cnv-make-map --out tmp_clu > /dev/null
awk '{print $1, $2, (NR <= 7)? "cA" : "cB"}' tmp_clu.fam > tmp_clu.clst
echo "F99 S693 cZ" >> tmp_clu.clst
w="--within tmp_clu.clst --cnv-count tmp_clu.genes"
plink --cfile tmp_clu --cnv-test $n $w --seed 6 --out tmp_wpos > /dev/null
exact pos 1 0 tmp_clu "" tmp_clu.clst tmp_wpos.cnv.summary.mperm $n
r=$?
plink --cfile tmp_clu --cnv-test-region $n $w --seed 7 --out tmp_wreg > /dev/null
exact region 1 0 tmp_clu tmp_clu.genes tmp_clu.clst tmp_wreg.cnv.regional.summary.mperm $n || r=1
plink --cfile tmp_clu --cnv-indiv-perm $n $w --seed 8 --out tmp_wbd > /dev/null
exact burden 1 0 tmp_clu tmp_clu.genes tmp_clu.clst tmp_wbd.cnv.grp.summary.mperm $n || r=1
check "--within: --cnv-test/--cnv-test-region/--cnv-indiv-perm match exact within-cluster p-values" $r

# Quantitative trait: 7 samples (5040 phenotype orders).
awk -v n=7 -v max_seg=3 -v qt=1 -v miss=0 -v gene_ct=0 -v seed=21 -v prefix=tmp_qt -f make_cnv.awk
plink --cfile tmp_qt --cnv-make-map --out tmp_qt > /dev/null
plink --cfile tmp_qt --cnv-test $n --seed 9 --out tmp_qpos > /dev/null
exact qtpos 2 0 tmp_qt "" "" tmp_qpos.cnv.qt.summary.mperm $n
r=$?
plink --cfile tmp_qt --cnv-test 1sided $n --seed 10 --out tmp_qpos1 > /dev/null
exact qtpos 1 0 tmp_qt "" "" tmp_qpos1.cnv.qt.summary.mperm $n || r=1
check "QT --cnv-test (2-sided default, and 1sided) EMP1/EMP2 are exact" $r

# Samples with missing phenotypes are left out of the tests (so every report
# and permutation, given the same seed, must match a run without them), but
# are listed in .cnv.indiv.
awk -v n=60 -v max_seg=4 -v qt=0 -v miss=0.15 -v gene_ct=12 -v seed=41 -v prefix=tmp_mp -f make_cnv.awk
plink --cfile tmp_mp --cnv-make-map --out tmp_mp > /dev/null
awk '$6 != -9' tmp_mp.fam > tmp_mp_nomiss.fam
r=0
for f in fam cnv.map cnv genes; do
    [[ $f == fam ]] || cp tmp_mp.$f tmp_mp_nomiss.$f
done
m="--cnv-test 200 --cnv-test-region 200 --cnv-indiv-perm 200 --cnv-count tmp_mp.genes --seed 11"
plink --cfile tmp_mp $m --out tmp_mpa > /dev/null
plink --cfile tmp_mp_nomiss $m --out tmp_mpb > /dev/null
for s in cnv.summary cnv.summary.mperm cnv.regional.summary cnv.regional.summary.mperm cnv.grp.summary cnv.grp.summary.mperm; do
    cmp -s tmp_mpa.$s tmp_mpb.$s || r=1
done
miss_ct=$(awk '$6 == -9' tmp_mp.fam | wc -l)
indiv_ct=$(awk 'NR > 1' tmp_mpa.cnv.indiv | wc -l)
[[ $miss_ct -gt 0 && $indiv_ct -eq 60 ]] || r=1
check "missing-phenotype samples don't affect the tests but are in .cnv.indiv" $r

# The autogenerated (short) .cnv.map omits segment end positions; segment
# counts at the positions it shares with a full map must be the same.
mkdir -p tmp_autogen
cp tmp_mp.cnv tmp_mp.fam tmp_autogen/
rm -f tmp_autogen/tmp_mp.cnv.map
plink --cfile tmp_autogen/tmp_mp --cnv-test --out tmp_autogen/out > /dev/null
r=$?
[[ -f tmp_autogen/tmp_mp.cnv.map ]] || r=1
join <(awk 'NR > 1 {print $1 "_" $3, $4, $5}' tmp_mpa.cnv.summary | sort) <(awk 'NR > 1 {print $1 "_" $3, $4, $5}' tmp_autogen/out.cnv.summary | sort) | awk '{if ($2 != $4 || $3 != $5) bad++} END {exit (bad || (NR < 10))}' || r=1
check "autogenerated .cnv.map gives the same segment counts as a full one" $r

# --cnv-count/--cnv-intersect are inclusive: a segment which only shares an
# endpoint with a region intersects it.  (PLINK 1.07's --cnv-count didn't
# count such segments.)
printf 'A A 0 0 1 2\nB B 0 0 1 1\n' > tmp_edge.fam
printf 'FID IID CHR BP1 BP2 TYPE SCORE SITES\nA A 1 1000 2000 1 10 5\nA A 1 5000 6000 1 10 5\nB B 1 9000 9500 1 10 5\n' > tmp_edge.cnv
printf '1 2000 3000 touch_end\n1 4000 5000 touch_start\n1 7000 8000 none\n' > tmp_edge.genes
plink --cfile tmp_edge --cnv-indiv-perm --cnv-count tmp_edge.genes --out tmp_edge > /dev/null
plink --cfile tmp_edge --cnv-write --cnv-intersect tmp_edge.genes --out tmp_edge_w > /dev/null
[[ "$(awk '$1 == "A" {print $4, $7}' tmp_edge.cnv.indiv)" == "2 2" && $(awk 'NR > 1' tmp_edge_w.cnv | wc -l) -eq 2 ]]
check "--cnv-count/--cnv-intersect count segments sharing an endpoint with a region" $?

# A segment on a chromosome with no .cnv.map positions is dropped (and must
# not be mapped to the next chromosome's positions).  --update-ids can make
# sample IDs longer than in the .cnv file; --cnv-write must still copy the
# rest of each line intact.
printf '1\tp1\t0\t1000\n1\tp2\t0\t2001\n3\tp3\t0\t1500\n' > tmp_edge2.cnv.map
printf 'FID IID CHR BP1 BP2 TYPE SCORE SITES\nA A 1 1000 2000 1 10.25 5\nA A 2 1000 2000 3 11.5 6\nB B 1 1500 1600 0 12 7\n' > tmp_edge2.cnv
cp tmp_edge.fam tmp_edge2.fam
printf 'A A LongerFamilyId LongerIndividualId\n' > tmp_edge2.ids
plink --cfile tmp_edge2 --cnv-indiv-perm --out tmp_edge2 > /dev/null
r=$?
[[ "$(awk '$1 == "A" {print $4}' tmp_edge2.cnv.indiv)" == "1" ]] || r=1
plink --cfile tmp_edge2 --cnv-write --update-ids tmp_edge2.ids --out tmp_edge2_w > /dev/null || r=1
[[ "$(awk 'NR == 2' tmp_edge2_w.cnv)" == "$(printf 'LongerFamilyId\tLongerIndividualId\t1\t1000\t2000\t1\t10.25\t5')" ]] || r=1
check "segments on chromosomes without .cnv.map positions are dropped; --cnv-write + --update-ids" $r

# --cnv-write output, reloaded, must give the same results as applying the
# filters directly.
f="--cnv-del --cnv-kb 4 --cnv-score 10 --cnv-max-sites 180 --cnv-exclude tmp_mp.genes"
plink --cfile tmp_mp $f --cnv-write --out tmp_wr > /dev/null
cp tmp_mp.cnv.map tmp_wr.cnv.map
plink --cfile tmp_mp $f --cnv-indiv-perm --out tmp_wr_direct > /dev/null
plink --cfile tmp_wr --cnv-indiv-perm --out tmp_wr_reload > /dev/null
cmp -s tmp_wr_direct.cnv.indiv tmp_wr_reload.cnv.indiv && cmp -s tmp_wr_direct.cnv.grp.summary tmp_wr_reload.cnv.grp.summary
check "--cnv-write output reloads to the same results as filtering directly" $?

# Errors.
r=0
plink --cfile tmp_qt --cnv-indiv-perm --out tmp_err > /dev/null 2>&1 && r=1
plink --cfile tmp_small --cnv-test-region --out tmp_err > /dev/null 2>&1 && r=1
plink --cfile tmp_small --out tmp_err > /dev/null 2>&1 && r=1
plink --cfile tmp_small --cnv-write --cnv-test-window 5 --out tmp_err > /dev/null 2>&1 && r=1
check "invalid CNV command combinations are rejected" $r

# Comparisons with PLINK 1.07.
checks107=(
    "--cnv-make-map matches PLINK 1.07"
    "--cnv-write with each filter matches PLINK 1.07"
    ".cnv.indiv and --cnv-test .cnv.summary match PLINK 1.07"
    "--cnv-test-window .cnv.summary matches PLINK 1.07"
    "--cnv-indiv-perm .cnv.grp.summary matches PLINK 1.07"
    "--within .cnv.grp.summary matches PLINK 1.07"
    "--cnv-test-region .cnv.regional.summary matches PLINK 1.07"
    "QT --cnv-test .cnv.qt.summary matches PLINK 1.07"
)
if [[ ! -x "$plink107" ]]; then
    echo "note: PLINK 1.07 not found at $plink107; skipping checks that need it"
    for c in "${checks107[@]}"; do
        echo "skipped: $c"
    done
    exit $failed
fi
p107() {
    command "$plink107" --noweb "$@"
}

awk -v n=80 -v max_seg=4 -v qt=0 -v miss=0 -v gene_ct=20 -v seed=51 -v prefix=tmp_cc -f make_cnv.awk
awk -v n=80 -v max_seg=4 -v qt=1 -v miss=0 -v gene_ct=0 -v seed=51 -v prefix=tmp_q107 -f make_cnv.awk
awk '{print $1, $2, ($1 ~ /[02468]$/)? "even" : "odd"}' tmp_cc.fam > tmp_cc.clst

mkdir -p tmp_107
cp tmp_cc.cnv tmp_cc.fam tmp_107/
p107 --cfile tmp_cc --cnv-make-map --out tmp_107/tmp_cc > /dev/null
plink --cfile tmp_cc --cnv-make-map --out tmp_cc > /dev/null
cmp -s <(awk '{print $1, $4}' tmp_107/tmp_cc.cnv.map) <(awk '{print $1, $4}' tmp_cc.cnv.map)
check "${checks107[0]}" $?
plink --cfile tmp_q107 --cnv-make-map --out tmp_q107 > /dev/null

r=0
while read -r f; do
    p107 --cfile tmp_cc --cnv-write $f --out tmp_w107 > /dev/null
    plink --cfile tmp_cc --cnv-write $f --out tmp_w19 > /dev/null
    if ! awk -v c1=1,2,3,4,5,6,7,8 -v c2=1,2,3,4,5,6,7,8 -f ../compare_cols.awk tmp_w107.cnv tmp_w19.cnv; then
        echo "  (--cnv-write $f)"
        r=1
    fi
    awk -v c1=1,2,3,4,5,6 -v c2=1,2,3,4,5,6 -v skip1=0 -v skip2=0 -f ../compare_cols.awk tmp_w107.fam tmp_w19.fam || r=1
done <<EOF
--cnv-del --cnv-kb 10 --cnv-score 5 --cnv-max-sites 150
--cnv-dup --cnv-max-kb 20 --cnv-sites 50 --cnv-max-score 40
--cnv-exclude tmp_cc.genes
--cnv-intersect tmp_cc.genes --cnv-overlap 0.3
--cnv-intersect tmp_cc.genes --cnv-union-overlap 0.2
--cnv-intersect tmp_cc.genes --cnv-region-overlap 0.5
--cnv-intersect tmp_cc.genes --cnv-disrupt
EOF
check "${checks107[1]}" $r

p107 --cfile tmp_cc --cnv-count tmp_cc.genes --out tmp_s107 > /dev/null
plink --cfile tmp_cc --cnv-test --cnv-count tmp_cc.genes --out tmp_s19 > /dev/null
awk -v c1=1,2,3,4,5,6,7 -v c2=1,2,3,4,5,6,7 -v abstol=0.0006 -f ../compare_cols.awk tmp_s107.cnv.indiv tmp_s19.cnv.indiv
r=$?
awk -v c1=1,2,3,4,5 -v c2=1,2,3,4,5 -f ../compare_cols.awk tmp_s107.cnv.summary tmp_s19.cnv.summary || r=1
check "${checks107[2]}" $r

p107 --cfile tmp_cc --cnv-test-window 4 --out tmp_tw107 > /dev/null
plink --cfile tmp_cc --cnv-test --cnv-test-window 4 --out tmp_tw19 > /dev/null
awk -v c1=1,2,3,4,5 -v c2=1,2,3,4,5 -f ../compare_cols.awk tmp_tw107.cnv.summary tmp_tw19.cnv.summary
check "${checks107[3]}" $?

p107 --cfile tmp_cc --cnv-indiv-perm --mperm 1 --cnv-count tmp_cc.genes --out tmp_g107 > /dev/null
plink --cfile tmp_cc --cnv-indiv-perm --cnv-count tmp_cc.genes --out tmp_g19 > /dev/null
awk -v c1=1,2,3,4 -v c2=1,2,3,4 -f ../compare_cols.awk tmp_g107.cnv.grp.summary tmp_g19.cnv.grp.summary
check "${checks107[4]}" $?

p107 --cfile tmp_cc --cnv-indiv-perm --mperm 1 --within tmp_cc.clst --out tmp_gw107 > /dev/null
plink --cfile tmp_cc --cnv-indiv-perm --within tmp_cc.clst --out tmp_gw19 > /dev/null
# PLINK 1.07 names two of the per-cluster rows differently, and orders
# clusters by first appearance rather than by name
awk -v c1=1,2,3,4 -v c2=1,2,3,4 -v skip1=0 -v skip2=0 -f ../compare_cols.awk <(sed 's/KBTOT/TOTKB/; s/KBAVG/AVGKB/' tmp_gw107.cnv.grp.summary | sort -k1,1 -k2,2) <(sort -k1,1 -k2,2 tmp_gw19.cnv.grp.summary)
check "${checks107[5]}" $?

r=0
for o in "" "--cnv-overlap 0.4" "--cnv-disrupt"; do
    p107 --cfile tmp_cc --cnv-test-region --cnv-intersect tmp_cc.genes $o --out tmp_r107 > /dev/null
    plink --cfile tmp_cc --cnv-test-region --cnv-intersect tmp_cc.genes $o --out tmp_r19 > /dev/null
    awk -v c1=1,2,3,4,5,6 -v c2=1,2,3,4,5,6 -f ../compare_cols.awk tmp_r107.cnv.regional.summary tmp_r19.cnv.regional.summary || r=1
done
check "${checks107[6]}" $r

mkdir -p tmp_107q
cp tmp_q107.cnv tmp_q107.fam tmp_q107.cnv.map tmp_107q/
p107 --cfile tmp_107q/tmp_q107 --mperm 1 --out tmp_107q/out > /dev/null
plink --cfile tmp_q107 --cnv-test --out tmp_q19 > /dev/null
awk -v c1=1,2,3,4,5,6 -v c2=1,2,3,4,5,6 -f ../compare_cols.awk tmp_107q/out.cnv.qt.summary tmp_q19.cnv.qt.summary
check "${checks107[7]}" $?

exit $failed
