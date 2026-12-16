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

# Frequency filters, against freq_ref.awk.  Frequencies include the segments
# of samples with missing phenotypes.
awk -v n=150 -v max_seg=4 -v qt=0 -v miss=0.1 -v gene_ct=0 -v seed=61 -v span=400000 -v prefix=tmp_fq -f make_cnv.awk
plink --cfile tmp_fq --cnv-make-map --out tmp_fq > /dev/null
total_ct=$(awk 'NR > 1' tmp_fq.cnv | wc -l)
r=0
while read -r mode k x m2 flags; do
    plink --cfile tmp_fq --cnv-write $flags --out tmp_fqo > /dev/null || r=1
    awk 'NR > 1 {print $1, $2, $3, $4, $5}' tmp_fqo.cnv > tmp_fq_19.txt
    awk -v cnv=tmp_fq.cnv -v map=tmp_fq.cnv.map -v mode=$mode -v k=$k -v x=$x -v method2=$m2 -f freq_ref.awk > tmp_fq_ref.txt
    kept_ct=$(wc -l < tmp_fq_ref.txt)
    if ! cmp -s tmp_fq_19.txt tmp_fq_ref.txt || [[ $kept_ct -eq 0 || $kept_ct -eq $total_ct ]]; then
        echo "  (mismatch or trivial result: $flags)"
        r=1
    fi
done <<EOF
above 3 0 0 --cnv-freq-exclude-above 3
above 3 0.5 0 --cnv-freq-exclude-above 3 --cnv-freq-overlap 0.5
below 4 0 0 --cnv-freq-exclude-below 4
below 4 0.3 0 --cnv-freq-exclude-below 4 --cnv-freq-overlap 0.3
incl 2 0 0 --cnv-freq-include-exact 2
incl 2 0.5 0 --cnv-freq-include-exact 2 --cnv-freq-overlap 0.5
excl 2 0 0 --cnv-freq-exclude-exact 2
excl 3 0.4 0 --cnv-freq-exclude-exact 3 --cnv-freq-overlap 0.4
above 2 0 1 --cnv-freq-method2 --cnv-freq-exclude-above 2
below 3 0.3 1 --cnv-freq-method2 0.3 --cnv-freq-exclude-below 3
incl 2 0.5 1 --cnv-freq-method2 0.5 --cnv-freq-include-exact 2
excl 1 0.5 1 --cnv-freq-method2 0.5 --cnv-freq-exclude-exact 1
EOF
for x in 0 0.5 1; do
    plink --cfile tmp_fq --cnv-write freq --cnv-freq-method2 $x --out tmp_fqo > /dev/null || r=1
    awk 'NR > 1 {print $1, $2, $3, $4, $5, $9}' tmp_fqo.cnv > tmp_fq_19.txt
    awk -v cnv=tmp_fq.cnv -v map=tmp_fq.cnv.map -v mode=counts -v x=$x -v method2=1 -f freq_ref.awk > tmp_fq_ref.txt
    cmp -s tmp_fq_19.txt tmp_fq_ref.txt || r=1
done
check "--cnv-freq-... filters and --cnv-write freq counts match the reference implementation" $r

# The frequency filters don't depend on whether the .cnv.map has segment end
# positions; the deprecated --cnv-overlap spelling works; and analyses see
# the filtered segments.
mkdir -p tmp_fq_short
cp tmp_fq.cnv tmp_fq.fam tmp_fq_short/
rm -f tmp_fq_short/tmp_fq.cnv.map
f="--cnv-freq-exclude-above 3 --cnv-freq-overlap 0.5"
plink --cfile tmp_fq $f --cnv-write --out tmp_fq_long > /dev/null
plink --cfile tmp_fq_short/tmp_fq $f --cnv-write --out tmp_fq_short/out > /dev/null
cmp -s tmp_fq_long.cnv tmp_fq_short/out.cnv
r=$?
plink --cfile tmp_fq --cnv-freq-exclude-above 3 --cnv-overlap 0.5 --cnv-write --out tmp_fq_dep > /dev/null
cmp -s tmp_fq_long.cnv tmp_fq_dep.cnv || r=1
cp tmp_fq.cnv.map tmp_fq_long.cnv.map
plink --cfile tmp_fq $f --cnv-indiv-perm --out tmp_fq_direct > /dev/null
plink --cfile tmp_fq_long --cnv-indiv-perm --out tmp_fq_reload > /dev/null
cmp -s tmp_fq_direct.cnv.indiv tmp_fq_reload.cnv.indiv || r=1
cmp -s tmp_fq_direct.cnv.grp.summary tmp_fq_reload.cnv.grp.summary || r=1
check "frequency filters: short .cnv.map, --cnv-overlap spelling, and downstream analysis" $r

# Small cases from a review of 1.9.2.  Five samples carry the segment
# 1000-10000 and five don't; the autogenerated .cnv.map then has positions
# 1000 and 10001 only.
awk 'BEGIN { for (i = 1; i <= 10; i++) print i, i, 0, 0, 1, 100 + i }' > tmp_rv.fam
awk 'BEGIN { for (i = 1; i <= 5; i++) print i, i, 1, 1000, 10000, 1, 50, 10 }' > tmp_rv.cnv
awk '{ $6 -= 105.5; print }' tmp_rv.fam > tmp_rvc.fam
cp tmp_rv.cnv tmp_rvc.cnv
# A QT position covered by no sample (10001) has no statistic; it used to
# compare the overall mean against 0, so EMP2 depended on the phenotype's
# origin.
plink --cfile tmp_rv --cnv-test 2000 --seed 1 --out tmp_rv > /dev/null
plink --cfile tmp_rvc --cnv-test 2000 --seed 1 --out tmp_rvc > /dev/null
cmp -s tmp_rv.cnv.qt.summary.mperm tmp_rvc.cnv.qt.summary.mperm
r=$?
awk '$3 == 10001 { na = ($4 == "NA") && ($5 == "NA") } END { exit !na }' tmp_rv.cnv.qt.summary.mperm || r=1
check "QT --cnv-test p-values don't depend on the phenotype's origin" $r
# --cnv-test-window extends [BP1, BP2], not the outermost covered map
# positions, so it doesn't depend on which positions the map has.
plink --cfile tmp_rv --cnv-test --cnv-test-window 1 --out tmp_rvw > /dev/null
awk '$3 == 10001 { ok = ($4 == 5) } END { exit !ok }' tmp_rvw.cnv.qt.summary
check "--cnv-test-window extends from BP1/BP2" $?
# One case with five disjoint segments in one region, two controls without
# any: the region is hit by one case, not five (which gave a negative
# chi-square), and with a 1 kb window the five segments cover position 2000
# once, so the noncarriers' mean is 30, not 70.
printf 'A A 0 0 1 2\nB B 0 0 1 2\nC C 0 0 1 1\nD D 0 0 1 1\n' > tmp_rvm.fam
echo "1 1 10000 r" > tmp_rvm.genes
awk 'BEGIN { for (i = 1; i <= 5; i++) print "A A 1", 1000 * i, 1000 * i + 100, 1, 50, 5 }' > tmp_rvm.cnv
plink --cfile tmp_rvm --cnv-test-region --cnv-count tmp_rvm.genes --out tmp_rvm > /dev/null
awk 'NR == 2 { exit !(($5 == 1) && ($6 == 0)) }' tmp_rvm.cnv.regional.summary
r=$?
awk '{ $6 = 10 * NR; print }' tmp_rvm.fam > tmp_rvq.fam
cp tmp_rvm.cnv tmp_rvq.cnv
plink --cfile tmp_rvq --cnv-test --cnv-test-window 1 --out tmp_rvq > /dev/null
awk '$3 == 2000 { ok = ($4 == 1) && ($5 == 10) && ($6 == 30) } END { exit !ok }' tmp_rvq.cnv.qt.summary || r=1
check "--cnv-test/--cnv-test-region count each sample at most once" $r

# Errors.
r=0
plink --cfile tmp_qt --cnv-indiv-perm --out tmp_err > /dev/null 2>&1 && r=1
plink --cfile tmp_small --cnv-test-region --out tmp_err > /dev/null 2>&1 && r=1
plink --cfile tmp_small --out tmp_err > /dev/null 2>&1 && r=1
plink --cfile tmp_small --cnv-write --cnv-test-window 5 --out tmp_err > /dev/null 2>&1 && r=1
plink --cfile tmp_small --cnv-write --cnv-freq-method2 0.5 --out tmp_err > /dev/null 2>&1 && r=1
plink --dummy 8 8 --cnv-freq-exclude-above 3 --make-bed --out tmp_err > /dev/null 2>&1 && r=1
plink --cfile tmp_small --cnv-make-map --cnv-freq-exclude-above 3 --out tmp_err > /dev/null 2>&1 && r=1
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
    "--cnv-freq-... filters match PLINK 1.07"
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
# PLINK 1.9's positional and regional tests count each sample at most once
# (PLINK 1.07 counted segments, mixing segment counts with sample totals), so
# their reports are compared on copies with one segment per sample, where the
# two agree.
for x in tmp_cc tmp_q107; do
    awk 'NR == 1 || !seen[$1 " " $2]++' $x.cnv > ${x}1.cnv
    cp $x.fam ${x}1.fam
    plink --cfile ${x}1 --cnv-make-map --out ${x}1 > /dev/null
done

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
p107 --cfile tmp_cc1 --cnv-count tmp_cc.genes --out tmp_s107 > /dev/null
plink --cfile tmp_cc1 --cnv-test --cnv-count tmp_cc.genes --out tmp_s19 > /dev/null
awk -v c1=1,2,3,4,5 -v c2=1,2,3,4,5 -f ../compare_cols.awk tmp_s107.cnv.summary tmp_s19.cnv.summary || r=1
check "${checks107[2]}" $r

p107 --cfile tmp_cc1 --cnv-test-window 4 --out tmp_tw107 > /dev/null
plink --cfile tmp_cc1 --cnv-test --cnv-test-window 4 --out tmp_tw19 > /dev/null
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
    p107 --cfile tmp_cc1 --cnv-test-region --cnv-intersect tmp_cc.genes $o --out tmp_r107 > /dev/null
    plink --cfile tmp_cc1 --cnv-test-region --cnv-intersect tmp_cc.genes $o --out tmp_r19 > /dev/null
    awk -v c1=1,2,3,4,5,6 -v c2=1,2,3,4,5,6 -f ../compare_cols.awk tmp_r107.cnv.regional.summary tmp_r19.cnv.regional.summary || r=1
done
check "${checks107[6]}" $r

mkdir -p tmp_107q
cp tmp_q1071.cnv tmp_q1071.fam tmp_q1071.cnv.map tmp_107q/
p107 --cfile tmp_107q/tmp_q1071 --mperm 1 --out tmp_107q/out > /dev/null
plink --cfile tmp_q1071 --cnv-test --out tmp_q19 > /dev/null
awk -v c1=1,2,3,4,5,6 -v c2=1,2,3,4,5,6 -f ../compare_cols.awk tmp_107q/out.cnv.qt.summary tmp_q19.cnv.qt.summary
check "${checks107[7]}" $?

# PLINK 1.07's --cnv-freq-method2 mishandles --cnv-freq-exclude-above (it
# also removes segments with counts below k) and --cnv-freq-exclude-exact
# (treated like --cnv-freq-include-exact), so those aren't compared.
awk -v n=150 -v max_seg=4 -v qt=0 -v miss=0 -v gene_ct=0 -v seed=71 -v span=400000 -v prefix=tmp_fq107 -f make_cnv.awk
plink --cfile tmp_fq107 --cnv-make-map --out tmp_fq107 > /dev/null
r=0
while IFS='|' read -r f107 f19; do
    p107 --cfile tmp_fq107 --cnv-write $f107 --out tmp_fqw107 > /dev/null
    plink --cfile tmp_fq107 --cnv-write $f19 --out tmp_fqw19 > /dev/null
    awk 'NR > 1 {print $1, $2, $3, $4, $5, $9}' tmp_fqw107.cnv > tmp_fqw107.txt
    awk 'NR > 1 {print $1, $2, $3, $4, $5, $9}' tmp_fqw19.cnv > tmp_fqw19.txt
    if ! cmp -s tmp_fqw107.txt tmp_fqw19.txt; then
        echo "  (--cnv-write $f19)"
        r=1
    fi
done <<EOF
--cnv-freq-exclude-above 3|--cnv-freq-exclude-above 3
--cnv-freq-exclude-above 3 --cnv-overlap 0.5|--cnv-freq-exclude-above 3 --cnv-freq-overlap 0.5
--cnv-freq-exclude-below 4 --cnv-overlap 0.3|--cnv-freq-exclude-below 4 --cnv-freq-overlap 0.3
--cnv-freq-include-exact 2|--cnv-freq-include-exact 2
--cnv-freq-exclude-exact 3 --cnv-overlap 0.4|--cnv-freq-exclude-exact 3 --cnv-freq-overlap 0.4
--cnv-freq-method2 0.3 --cnv-freq-exclude-below 3|--cnv-freq-method2 0.3 --cnv-freq-exclude-below 3
--cnv-freq-method2 0.5 --cnv-freq-include-exact 2|--cnv-freq-method2 0.5 --cnv-freq-include-exact 2
--cnv-freq-method2 0.5 --cnv-write-freq|freq --cnv-freq-method2 0.5
--cnv-freq-method2 1 --cnv-write-freq|freq --cnv-freq-method2 1
EOF
check "${checks107[8]}" $r

exit $failed
