#!/bin/bash

# PLINK 1.9 code paths that are only reached when the workspace is small
# relative to the input: multi-pass conversions and merges, and block-wise
# LD, epistasis, --lasso, --meta-analysis and set-test computations.  --debug
# lets --memory go below its usual 64 MB minimum, so these run on small
# inputs here.  Each check compares a low-memory run with a normal one.  The
# epistasis and --meta-analysis checks failed before their fixes.
#
# Usage: ./run_tests.sh {plink 1.9 dir} {plink2 build dir} {up to 2 plink2 args}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.  {plink2 build dir} defaults to
# ../../../2.0/build_dynamic; plink2 is only used to write an
# individual-major .bed.

set -uo pipefail

# plink 1.9 from {plink 1.9 dir}, or from the PATH if that is empty or omitted.
plink19="${1:+$1/}plink"
plink() {
    command "$plink19" "$@"
}
# plink with a workspace of $1 MB.
plink_mem() {
    local mem=$1
    shift
    command "$plink19" --debug --memory "$mem" "$@"
}
plink2="${2:-../../../2.0/build_dynamic}/plink2 ${3:-} ${4:-}"

failed=0
check() {
    if [[ "$2" -eq 0 ]]; then
        echo "ok: $1"
    else
        echo "FAILED: $1"
        failed=1
    fi
}

# Succeeds if every output file of run $1 except the log is identical to the
# same file of run $2, and there is at least one.
same_outputs() {
    local f n=0
    for f in "$1".*; do
        case "$f" in
            *.log) continue ;;
        esac
        n=$((n + 1))
        cmp -s "$f" "$2${f#$1}" || return 1
    done
    test $n -gt 0
}

# Succeeds if log $1.log reports a "Performing N-pass $2" step with N > 1.
multipass() {
    grep -Eq "Performing ([2-9]|[1-9][0-9]+)-pass $2" "$1.log"
}

# Runs "plink {args}" with a normal workspace and with a $1 MB one, writing
# tmp_$2_n.* and tmp_$2_l.*, and succeeds if both runs succeed and their
# outputs match.
compare_mem() {
    local mem=$1 name=$2
    shift 2
    rm -f tmp_"$name"_n.* tmp_"$name"_l.*
    plink "$@" --out tmp_"$name"_n > /dev/null &&
        plink_mem "$mem" "$@" --out tmp_"$name"_l > /dev/null &&
        same_outputs tmp_"$name"_n tmp_"$name"_l
}

# 2000 samples x 8000 variants (4 MB of genotypes), with the .bim positions
# shuffled in a copy.
plink --dummy 2000 8000 0.05 acgt --seed 2 --make-bed --out tmp_big > /dev/null
awk 'BEGIN { s = 5 }
     { s = (s * 69069 + 1) % 4294967296; $4 = 1 + int(s / 430); print }' OFS='\t' tmp_big.bim > tmp_shuf.bim
cp tmp_big.bed tmp_shuf.bed
cp tmp_big.fam tmp_shuf.fam

# --- .ped -> .bed ---

# 1500 samples x 4000 variants: 1.5 MB of genotypes, so a 1 MB workspace
# needs at least two passes.  Variants of it with multi-character alleles
# (ped_to_bed_multichar_allele()) and with an unsorted .map.
# The multi-character allele copy edits whole lines instead of assigning
# fields: mawk rebuilds the 8006-field record on every field assignment, which
# took tens of minutes.  Two passes are needed because each match consumes the
# space after the allele, so the next allele of a consecutive pair is missed.
# (None of the first six fields is "A".)
plink --dummy 1500 4000 0.05 acgt --seed 3 --recode --out tmp_ped > /dev/null
awk '{ s = $0 " "; gsub(/ A /, " AT ", s); gsub(/ A /, " AT ", s); print substr(s, 1, length(s) - 1) }' tmp_ped.ped > tmp_pedmc.ped
cp tmp_ped.map tmp_pedmc.map
awk 'BEGIN { s = 7 }
     { s = (s * 69069 + 1) % 4294967296; $4 = 1 + int(s / 430); print }' OFS='\t' tmp_ped.map > tmp_pedus.map
cp tmp_ped.ped tmp_pedus.ped

for kind in ped pedmc pedus; do
    compare_mem 1 $kind --file tmp_$kind --make-bed && multipass tmp_${kind}_l ".bed write"
    check "multi-pass .ped -> .bed ($kind) matches single-pass" $?
done

# --- .bed sorting and individual-major input ---

# --make-bed sorts the shuffled variants in several passes.
compare_mem 1 sort --bfile tmp_shuf --make-bed
check "multi-pass --make-bed variant sort matches single-pass" $?

# sample_major_to_snp_major() transposes an individual-major .bed in blocks of
# variants.
$plink2 --bfile tmp_big --export ind-major-bed --out tmp_im > /dev/null
compare_mem 1 im --bfile tmp_im --make-bed && cmp -s tmp_im_l.bed tmp_big.bed
check "multi-pass individual-major .bed transpose matches the original" $?

# --- merge ---

# merge_datasets() needs a 4 MB buffer, so 6 MB leaves room for only part of
# the merged genotypes.  Merge modes 1 and 4 use different pass sizes, as does
# the mode 6 diff.
head -n 900 tmp_big.fam | cut -d ' ' -f 1,2 > tmp_k900.txt
head -n 4000 tmp_big.bim | cut -f 2 > tmp_e4000.txt
plink --bfile tmp_big --keep tmp_k900.txt --make-bed --out tmp_s1 > /dev/null
plink --bfile tmp_big --exclude tmp_e4000.txt --make-bed --out tmp_v2 > /dev/null
plink --bfile tmp_big --remove tmp_k900.txt --extract tmp_e4000.txt --make-bed --out tmp_s2v1 > /dev/null
for mode in 1 4; do
    compare_mem 6 merge$mode --bfile tmp_s1 --bmerge tmp_v2 --merge-mode $mode --make-bed && multipass tmp_merge${mode}_l merge
    check "multi-pass --merge-mode $mode matches single-pass" $?
done
compare_mem 6 diff --bfile tmp_big --bmerge tmp_s1 --merge-mode 6 && multipass tmp_diff_l diff
check "multi-pass --merge-mode 6 diff matches single-pass" $?
printf 'tmp_v2\ntmp_s2v1\n' > tmp_mlist.txt
compare_mem 6 mlist --bfile tmp_s1 --merge-list tmp_mlist.txt --make-bed && multipass tmp_mlist_l merge
check "multi-pass --merge-list matches single-pass" $?

# --- LD ---

head -n 600 tmp_big.bim | cut -f 2 > tmp_e600.txt
head -n 2000 tmp_big.bim | cut -f 2 > tmp_e2000.txt
compare_mem 1 r2w --bfile tmp_big --r2 --ld-window-r2 0
check "block-wise windowed --r2 matches normal-memory run" $?
compare_mem 1 r2sq --bfile tmp_big --extract tmp_e600.txt --r2 square
check "block-wise --r2 square matches normal-memory run" $?
compare_mem 1 rinter --bfile tmp_big --extract tmp_e2000.txt --r inter-chr --ld-window-r2 0.004
check "block-wise --r inter-chr matches normal-memory run" $?
compare_mem 1 prune --bfile tmp_big --indep-pairwise 50 5 0.01
check "low-memory --indep-pairwise matches normal-memory run" $?

# --- epistasis ---

# The worker threads of --fast-epistasis and --epistasis persist across
# blocks of second variants, and reused a stale first-variant index after the
# first block, so the .summary BEST_SNP column named the wrong partner.  Only
# multithreaded runs with several such blocks were affected.
plink --dummy 1000 1200 0.05 acgt --seed 4 --make-bed --out tmp_ep > /dev/null
for mod in "" boost joint-effects; do
    compare_mem 1 fe$mod --bfile tmp_ep --threads 4 --fast-epistasis $mod --epi1 0.001
    check "block-wise --fast-epistasis${mod:+ $mod} matches normal-memory run" $?
done
compare_mem 1 elog --bfile tmp_ep --threads 4 --epistasis --epi1 0.001
check "block-wise --epistasis (logistic) matches normal-memory run" $?
plink --dummy 2500 1200 0.05 acgt scalar-pheno --seed 5 --make-bed --out tmp_epq > /dev/null
compare_mem 1 elin --bfile tmp_epq --threads 4 --epistasis --epi1 0.001
check "block-wise --epistasis (linear) matches normal-memory run" $?

# --- --lasso ---

# lasso_bigmem() needs all 1500 x 3000 standardized genotypes (36 MB), so a
# 32 MB workspace falls back to lasso_smallmem().
plink --dummy 1500 3000 0.05 acgt scalar-pheno --seed 6 --make-bed --out tmp_la > /dev/null
compare_mem 32 lasso --bfile tmp_la --lasso 0.5 --seed 1
check "--lasso small-memory path matches large-memory path" $?

# --- --meta-analysis ---

# Three studies with 90000 variants each over two chromosomes.  The hash
# tables of the initial scan set the minimum workspace size, and only about 4
# MB of the workspace is free for the meta-analysis itself at that size,
# which isn't enough for all the variants at once.  So with the smallest
# workspace that works, the variants are meta-analyzed in several windows.
# The weighted Z-score accumulators were never zeroed (the zeroes went to the
# allele codes' slots instead), which went unnoticed while they sat on fresh
# pages, but gave garbage WEIGHTED_Z/P(WZ) values in later windows.
for s in 1 2 3; do
    awk -v s=$s 'function rnd() { s = (s * 69069 + 1) % 4294967296; return s / 4294967296 }
        BEGIN {
            print "CHR BP SNP A1 A2 NMISS OR SE P"
            for (i = 1; i <= 100000; i++) {
                if (rnd() < 0.1) continue
                print 1 + int(i / 50000), 10 * i, "rs" i, "A", "G", 1000 + int(100 * rnd()), exp(0.3 * (rnd() - 0.5)), 0.05 + 0.2 * rnd(), rnd()
            }
        }' > tmp_meta$s.txt
done
for mods in "weighted-z" "weighted-z study report-all" "weighted-z no-map"; do
    rm -f tmp_meta_n.* tmp_meta_l.*
    plink --meta-analysis tmp_meta1.txt tmp_meta2.txt tmp_meta3.txt + $mods --out tmp_meta_n > /dev/null
    st=1
    for mem in 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24; do
        if plink_mem $mem --meta-analysis tmp_meta1.txt tmp_meta2.txt tmp_meta3.txt + $mods --out tmp_meta_l > /dev/null 2>&1; then
            same_outputs tmp_meta_n tmp_meta_l
            st=$?
            break
        fi
    done
    check "windowed --meta-analysis ($mods) matches single-window run" $st
done

# Repeated IDs: both load passes must keep the same copy of each (the first
# usable one with compatible alleles, as in PLINK 1.07), since the first
# pass's per-variant file counts size the second pass's buffers.  In the
# first report, put an NA copy ahead of every 7th variant's real row and a
# reversed copy after every 11th; in the third, put an A/C copy ahead of
# every 13th.  (In the first report containing the variant, the A/C copy
# would become its reference; in the third, that only happens to variants
# reported once, which aren't written without 'report-all'.)
# The windowed run must still match the single-window run, and both must
# match the run on the original files.
awk 'NR == 1 { print; next }
    { line = $0 }
    NR % 7 == 0 { $7 = "NA"; print; $0 = line }
    { print }
    NR % 11 == 0 { $7 = 1 / $7; print }' tmp_meta1.txt > tmp_meta1_dup.txt
awk 'NR == 1 { print; next }
    NR % 13 == 0 { line = $0; $5 = "C"; $7 = 2; print; $0 = line }
    { print }' tmp_meta3.txt > tmp_meta3_dup.txt
rm -f tmp_meta_n.* tmp_meta_l.* tmp_meta_o.*
plink --meta-analysis tmp_meta1.txt tmp_meta2.txt tmp_meta3.txt + weighted-z study --out tmp_meta_o > /dev/null
plink --meta-analysis tmp_meta1_dup.txt tmp_meta2.txt tmp_meta3_dup.txt + weighted-z study --out tmp_meta_n > /dev/null
st=1
for mem in 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24; do
    if plink_mem $mem --meta-analysis tmp_meta1_dup.txt tmp_meta2.txt tmp_meta3_dup.txt + weighted-z study --out tmp_meta_l > /dev/null 2>&1; then
        cmp -s tmp_meta_o.meta tmp_meta_n.meta && cmp -s tmp_meta_n.meta tmp_meta_l.meta
        st=$?
        break
    fi
done
check "windowed --meta-analysis with repeated IDs keeps each file's first usable row" $st

# --- family-based tests ---

# --tdt mperm= sizes its permutation batches to fit the workspace.
# parentdt1 used to budget for one coin-flip array per permutation but
# allocate two, so it ran out of memory where parentdt2 fit.  150 trios with
# a discordant parent pair, and enough permutations to need batching.
awk 'BEGIN { for (i = 1; i <= 150; i++) { print i, "D 0 0 1 2 A A"; print i, "M 0 0 2 1 C C"; print i, "K D M 2 2 A C" } }' > tmp_trio.ped
echo "1 v1 0 10" > tmp_trio.map
for mode in parentdt1 parentdt2; do
    compare_mem 12 "$mode" --file tmp_trio --tdt mperm=400000 "$mode" --threads 1 --seed 3
    check "--tdt $mode in a 12 MB workspace matches normal-memory run" $?
done

# --- set-based tests ---

# construct_ld_map() (--set-test's within-set LD) runs in several blocks.
awk 'BEGIN { for (s = 0; s < 10; s++) { print "SET" s; for (i = 800 * s + 1; i <= 800 * s + 800; i++) print "snp" i; print "END"; print "" } }' > tmp_sets.txt
compare_mem 12 settest --bfile tmp_big --assoc mperm=100 --set-test --set tmp_sets.txt --threads 2 --seed 3
check "block-wise --set-test LD map matches normal-memory run" $?

exit $failed
