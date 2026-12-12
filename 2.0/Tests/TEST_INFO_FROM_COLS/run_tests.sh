#!/bin/bash

# --info-from-cols: importing table columns as INFO entries while writing a
# .pvar.

set -exo pipefail

expect_error() {
  local msg="$1"
  shift
  if "$@" > tmp_err.txt 2>&1; then
    echo "Expected failure: $*"
    exit 1
  fi
  grep -q "$msg" tmp_err.txt
}

cat > tmp_in.vcf <<'VCFEOF'
##fileformat=VCFv4.2
##contig=<ID=1>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=DB,Number=0,Type=Flag,Description="dbSNP membership">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2	S3
1	100	rs1	A	G	.	.	DP=30;AF=0.25;DB	GT	0/0	0/1	1/1
1	200	rs2	C	T	.	.	DP=12	GT	0/1	0/1	0/0
1	300	rs3	G	A,C	.	.	AF=0.1,0.2;DB	GT	0/1	1/2	0/0
1	400	rs4	T	A	.	.	.	GT	0/0	0/0	0/1
VCFEOF

$1/plink2 $2 $3 --vcf tmp_in.vcf --make-pgen --out tmp_data

# 1. --freq counts output (with POS, so the row key is #CHROM+POS+ID+REF+ALT),
#    imported under new names.  ALT_CTS is per-ALT;
#    rs3 being triallelic shows that, so it's declared Number=A.
$1/plink2 $2 $3 --pfile tmp_data --freq counts cols=+pos --out tmp_freq
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq.acount ALT_CTS,ID=AC OBS_CT,ID=AN --make-pgen --out plink2_freq
grep -qx '##INFO=<ID=AC,Number=A,Type=Integer,Description="Imported from column ALT_CTS by --info-from-cols">' plink2_freq.pvar
grep -qx '##INFO=<ID=AN,Number=1,Type=Integer,Description="Imported from column OBS_CT by --info-from-cols">' plink2_freq.pvar
cat > tmp_expected.txt <<'EOF'
rs1	DP=30;AF=0.25;DB;AC=3;AN=6
rs2	DP=12;AC=2;AN=6
rs3	AF=0.1,0.2;DB;AC=2,1;AN=6
rs4	AC=1;AN=6
EOF
grep -v '^#' plink2_freq.pvar | cut -f 3,6 > tmp_got.txt
diff tmp_expected.txt tmp_got.txt
# Genotypes are untouched.
$1/plink2 $2 $3 --pfile plink2_freq --pgen-diff tmp_data --out plink2_freq_diff
test "$(grep -vc '^#' plink2_freq_diff.pdiff)" = "0"

# 1b. Without both #CHROM and POS, rows are matched by ID alone, and other
#     variant-matching columns are ignored.  Default --freq output has
#     #CHROM but no POS; rs1's REF is wrong here, yet it still matches.  The
#     same goes for ID + POS and ID + REF.
$1/plink2 $2 $3 --pfile tmp_data --freq counts --out tmp_freq_nopos
sed 's/^1\trs1\tA\t/1\trs1\tT\t/' tmp_freq_nopos.acount > tmp_freq_nopos_badref.acount
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq_nopos_badref.acount ALT_CTS,ID=AC OBS_CT,ID=AN --make-pgen --out plink2_freq_nopos
grep -q 'rows are matched by ID' plink2_freq_nopos.log
diff plink2_freq.pvar plink2_freq_nopos.pvar
printf 'POS\tID\tREF\tV\n999\trs1\tT\t1\n' > tmp_posid.txt
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_posid.txt --make-just-pvar --out plink2_posid
test "$(awk '$3 == "rs1" {print $6}' plink2_posid.pvar)" = "DP=30;AF=0.25;DB;V=1"
printf 'ID\tREF\tV\nrs2\tA\t2\n' > tmp_idref.txt
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_idref.txt --make-just-pvar --out plink2_idref
grep -q 'rows are matched by ID' plink2_idref.log
test "$(awk '$3 == "rs2" {print $6}' plink2_idref.pvar)" = "DP=12;V=2"

# 1c. 'id-only' matches by ID even when #CHROM and POS are present (here
#     with a wrong POS and REF for rs1); without it, rs1 doesn't match.  The
#     modifier can appear anywhere among the column specs.
sed 's/^1\t100\trs1\tA\t/1\t999\trs1\tT\t/' tmp_freq.acount > tmp_freq_badpos.acount
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq_badpos.acount ALT_CTS,ID=AC id-only OBS_CT,ID=AN --make-pgen --out plink2_idonly
diff plink2_freq.pvar plink2_idonly.pvar
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq_badpos.acount id-only --make-just-pvar --out plink2_idonly_all
grep -q 'ALT_CTS=' plink2_idonly_all.pvar
if grep -q 'POS=\|REF=' plink2_idonly_all.pvar; then
  exit 1
fi
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq_badpos.acount ALT_CTS,ID=AC --make-just-pvar --out plink2_noidonly
grep -q '^Warning: 1 --info-from-cols row key did not match' plink2_noidonly.log

# 2. Round trip through --info-to-cols reproduces the .pvar, keeping the
#    original header declarations.
$1/plink2 $2 $3 --pfile tmp_data --info-to-cols all --out tmp_vinfo
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_vinfo.vinfo --make-just-pvar --out plink2_rt
diff tmp_data.pvar plink2_rt.pvar

# 3. Edited values replace existing ones; NA removes a key, and a Flag column
#    is 0/1.  Variants without a row keep their INFO.
cat > tmp_edit.txt <<'EOF'
ID	DP	DB
rs1	99	0
rs3	NA	1
EOF
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_edit.txt --make-just-pvar --out plink2_edit
cat > tmp_expected.txt <<'EOF'
rs1	AF=0.25;DP=99
rs2	DP=12
rs3	AF=0.1,0.2;DB
rs4	.
EOF
grep -v '^#' plink2_edit.pvar | cut -f 3,6 > tmp_got.txt
diff tmp_expected.txt tmp_got.txt
test "$(grep -c '^##INFO' plink2_edit.pvar)" = "3"

# 4. Number=A values follow a REF change made in the same run, both for the
#    existing AF key and the imported AC key.
printf 'rs3\tC\n' > tmp_ref.txt
$1/plink2 $2 $3 --pfile tmp_data --ref-allele force tmp_ref.txt 2 1 --info-from-cols tmp_freq.acount ALT_CTS,ID=AC --make-just-pvar --out plink2_permute
test "$(awk '$3 == "rs3" {print $4 "|" $5 "|" $6}' plink2_permute.pvar)" = "C|G,A|AF=.,0.1;DB;AC=.,2"

# 5. Row order doesn't matter.  A row whose key matches no loaded variant
#    (here an unknown ID, an unloaded chromosome, and a REF mismatch) is
#    skipped with a warning.
(head -n 1 tmp_freq.acount; tail -n +2 tmp_freq.acount | sort -r; printf '1\t500\trs99\tA\tC\t5\t6\n2\t100\trs1\tA\tG\t5\t6\n1\t100\trs1\tC\tG\t5\t6\n') > tmp_shuf.acount
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_shuf.acount ALT_CTS,ID=AC OBS_CT,ID=AN --make-pgen --out plink2_shuf
diff plink2_freq.pvar plink2_shuf.pvar
grep -q 'loaded for 4 variants\.' plink2_shuf.log
grep -q '^Warning: 3 --info-from-cols row keys did not match any loaded variant' plink2_shuf.log
# Same with a variant filtered out.
$1/plink2 $2 $3 --pfile tmp_data --exclude-snp rs2 --info-from-cols tmp_freq.acount ALT_CTS,ID=AC OBS_CT,ID=AN --make-just-pvar --out plink2_filtered
grep -q '^Warning: 1 --info-from-cols row key did not match any loaded variant' plink2_filtered.log
grep -v 'rs2' plink2_freq.pvar | diff - plink2_filtered.pvar

# 6. --sort-vars path.
cat > tmp_unsorted.vcf <<'VCFEOF'
##fileformat=VCFv4.2
##contig=<ID=1>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
1	300	rs3	G	A,C	.	.	.	GT	0/1
1	100	rs1	A	G	.	.	.	GT	0/1
1	200	rs2	C	T	.	.	.	GT	0/0
VCFEOF
printf 'ID\tSCORE\tTAG\nrs3\t1.5\tx\nrs1\t2\ty\nrs2\t-3\tNA\n' > tmp_score.txt
$1/plink2 $2 $3 --vcf tmp_unsorted.vcf --sort-vars --info-from-cols tmp_score.txt --make-pgen --out plink2_sorted
grep -qx '##INFO=<ID=SCORE,Number=1,Type=Float,Description="Imported from column SCORE by --info-from-cols">' plink2_sorted.pvar
grep -qx '##INFO=<ID=TAG,Number=1,Type=String,Description="Imported from column TAG by --info-from-cols">' plink2_sorted.pvar
cat > tmp_expected.txt <<'EOF'
rs1	SCORE=2;TAG=y
rs2	SCORE=-3
rs3	SCORE=1.5;TAG=x
EOF
grep -v '^#' plink2_sorted.pvar | cut -f 3,6 > tmp_got.txt
diff tmp_expected.txt tmp_got.txt

# 7. Input without an INFO column gains one.  With only biallelic variants,
#    an inferred ALT_FREQS is Number=1; Number=A has to be given.
$1/plink2 $2 $3 --pfile tmp_data --max-alleles 2 --make-bed --out tmp_bed
$1/plink2 $2 $3 --bfile tmp_bed --freq cols=+pos --out tmp_bfreq
$1/plink2 $2 $3 --bfile tmp_bed --info-from-cols tmp_bfreq.afreq ALT_FREQS OBS_CT --make-just-pvar --out plink2_bed_inferred
grep -q '^##INFO=<ID=ALT_FREQS,Number=1,Type=Float,' plink2_bed_inferred.pvar
$1/plink2 $2 $3 --bfile tmp_bed --info-from-cols tmp_bfreq.afreq ALT_FREQS,Number=A OBS_CT --make-just-pvar zs --out plink2_bed
$1/plink2 $2 $3 --zst-decompress plink2_bed.pvar.zst > plink2_bed.pvar
grep -q '^##INFO=<ID=ALT_FREQS,Number=A,Type=Float,' plink2_bed.pvar
grep -q '^##INFO=<ID=OBS_CT,Number=1,Type=Integer,' plink2_bed.pvar
cat > tmp_expected.txt <<'EOF'
rs1	PR;ALT_FREQS=0.5;OBS_CT=6
rs2	PR;ALT_FREQS=0.333333;OBS_CT=6
rs4	PR;ALT_FREQS=0.166667;OBS_CT=6
EOF
grep -v '^#' plink2_bed.pvar | cut -f 3,6 > tmp_got.txt
diff tmp_expected.txt tmp_got.txt

# 8. Number/Type given in column specs.  Type=String keeps numbers from being
#    declared numeric; Type=Flag implies Number=0, and Number=2 is checked.
printf 'ID\tN\tF\tP\nrs1\t5\t1\t1,2\nrs2\t7\t0\tNA\nrs4\t8\tNA\t3,4\n' > tmp_types.txt
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_types.txt N,ID=NS,Type=String F,ID=FL,Type=Flag P,ID=PAIR,Number=2,Type=Float --make-just-pvar --out plink2_types
grep -qx '##INFO=<ID=NS,Number=1,Type=String,Description="Imported from column N by --info-from-cols">' plink2_types.pvar
grep -qx '##INFO=<ID=FL,Number=0,Type=Flag,Description="Imported from column F by --info-from-cols">' plink2_types.pvar
grep -qx '##INFO=<ID=PAIR,Number=2,Type=Float,Description="Imported from column P by --info-from-cols">' plink2_types.pvar
cat > tmp_expected.txt <<'EOF'
rs1	DP=30;AF=0.25;DB;NS=5;FL;PAIR=1,2
rs2	DP=12;NS=7
rs3	AF=0.1,0.2;DB
rs4	NS=8;PAIR=3,4
EOF
grep -v '^#' plink2_types.pvar | cut -f 3,6 > tmp_got.txt
diff tmp_expected.txt tmp_got.txt
# Matching an existing declaration is fine.
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_vinfo.vinfo DP,Number=1,Type=Integer AF,Number=A DB,Type=Flag --make-just-pvar --out plink2_declared
diff tmp_data.pvar plink2_declared.pvar

# 9. Duplicate keys in the dataset are only an error when a row references
#    them.  With ID-only keys, any row naming a duplicated ID fails; with
#    longer keys, only rows whose full key is shared do.
cat > tmp_dup.vcf <<'VCFEOF'
##fileformat=VCFv4.2
##contig=<ID=1>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
1	100	dup	A	G	.	.	.	GT	0/1
1	200	dup	C	T	.	.	.	GT	0/1
1	200	dup	C	A	.	.	.	GT	0/1
VCFEOF
$1/plink2 $2 $3 --vcf tmp_dup.vcf --make-pgen --out tmp_dup
printf 'ID\tV\nrs1\t1\n' > tmp_unref.txt
$1/plink2 $2 $3 --pfile tmp_dup --info-from-cols tmp_unref.txt --make-just-pvar --out plink2_unref
grep -q '^Warning: 1 --info-from-cols row key did not match' plink2_unref.log
printf 'ID\tV\ndup\t1\n' > tmp_e.txt
expect_error 'matches multiple loaded variants' $1/plink2 $2 $3 --pfile tmp_dup --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf '#CHROM\tPOS\tID\tV\n1\t100\tdup\t1\n' > tmp_cpi.txt
$1/plink2 $2 $3 --pfile tmp_dup --info-from-cols tmp_cpi.txt --make-just-pvar --out plink2_cpi
test "$(grep -v '^#' plink2_cpi.pvar | cut -f 6 | tr '\n' ' ')" = "V=1 . . "
printf '#CHROM\tPOS\tID\tV\n1\t200\tdup\t1\n' > tmp_e.txt
expect_error 'matches multiple loaded variants' $1/plink2 $2 $3 --pfile tmp_dup --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf '#CHROM\tPOS\tID\tALT\tV\n1\t200\tdup\tA\t3\n1\t100\tdup\tG\t1\n1\t200\tdup\tT\t2\n' > tmp_dupkeys.txt
$1/plink2 $2 $3 --pfile tmp_dup --info-from-cols tmp_dupkeys.txt --make-just-pvar --out plink2_dup
test "$(grep -v '^#' plink2_dup.pvar | cut -f 6 | tr '\n' ' ')" = "V=1 V=2 V=3 "

# 10. Errors.
printf '#CHROM\tPOS\tID\tV\n1\tx\trs1\t1\n' > tmp_e.txt
expect_error 'Invalid POS' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf 'ID\tV\nrs1\t1\nrs1\t2\n' > tmp_e.txt
expect_error 'same row key as an earlier line' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf 'ID\tPR\nrs1\t1\n' > tmp_e.txt
expect_error 'cannot write INFO/PR' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf 'ID\tN\nrs1\t1\nrs2\tx\n' > tmp_e.txt
expect_error "isn't a valid Integer" $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt N,Type=Integer --make-just-pvar --out plink2_err
printf 'ID\tN\nrs1\t3000000000\n' > tmp_e.txt
expect_error "isn't a valid Integer" $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt N,Type=Integer --make-just-pvar --out plink2_err
$1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_bigint
grep -q '^##INFO=<ID=N,Number=1,Type=Float,' plink2_bigint.pvar
printf 'ID\tN\nrs1\t1,2,3\n' > tmp_e.txt
expect_error 'wrong number of values' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt N,Number=2 --make-just-pvar --out plink2_err
expect_error 'Number/Type for INFO key .DP. conflicts' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_vinfo.vinfo DP,Type=Float --make-just-pvar --out plink2_err
expect_error 'must go together' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt N,Number=0,Type=String --make-just-pvar --out plink2_err
expect_error 'Invalid Type' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt N,Type=Str --make-just-pvar --out plink2_err
expect_error 'Invalid Number' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt N,Number=B --make-just-pvar --out plink2_err
expect_error 'repeated field' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt N,ID=A,ID=B --make-just-pvar --out plink2_err
expect_error 'only ID=' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt N,Description=x --make-just-pvar --out plink2_err
printf 'ID\t1X\nrs1\t1\n' > tmp_e.txt
expect_error 'is not a valid INFO key' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf 'ID\tDB\nrs1\t2\n' > tmp_e.txt
expect_error 'invalid value for Flag' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf 'ID\tAF\nrs3\t0.5\n' > tmp_e.txt
expect_error 'wrong number of values' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf 'ID\tV\nrs1\ta;b\n' > tmp_e.txt
expect_error 'which INFO values cannot' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf 'ID\tV\tV\nrs1\t1\t2\n' > tmp_e.txt
expect_error 'would be imported more than once' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
printf 'CHROM\tV\n1\t1\n' > tmp_e.txt
expect_error 'No ID column' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_e.txt --make-just-pvar --out plink2_err
expect_error "No column named 'NOPE'" $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq.acount NOPE --make-just-pvar --out plink2_err
expect_error 'cannot import the REF column' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq.acount REF --make-just-pvar --out plink2_err
expect_error 'must be used with' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq.acount --freq --out plink2_err
expect_error 'requires the .pvar INFO column' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq.acount --make-pgen pvar-cols=-info --out plink2_err
expect_error 'multiallelic variant splitting' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq.acount --make-pgen multiallelics=- --out plink2_err
expect_error "Multiple --info-from-cols 'id-only'" $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq.acount id-only id-only --make-just-pvar --out plink2_err
expect_error 'named more than once' $1/plink2 $2 $3 --pfile tmp_data --info-from-cols tmp_freq.acount OBS_CT,ID=A1 OBS_CT,ID=A2 --make-just-pvar --out plink2_err

# 11. Multiple row blocks and a multithreaded hash-table build.  200000
#     variants on 2 chromosomes, where IDs ending in 0 appear twice (once per
#     chromosome); the table lists every other variant, in a different order,
#     plus some unmatched rows.  Output must not depend on the thread count.
awk 'BEGIN {
  OFS = "\t";
  print "##fileformat=VCFv4.2";
  print "#CHROM", "POS", "ID", "REF", "ALT";
  for (i = 1; i <= 200000; i++) {
    chr = (i <= 100000)? 1 : 2;
    id = (i % 10 == 0)? ("d" (i % 100000)) : ("v" i);
    print chr, i, id, "A", "G";
  }
}' > tmp_many.pvar
awk 'BEGIN {
  OFS = "\t";
  print "#CHROM", "POS", "ID", "V", "W";
  for (i = 199999; i >= 1; i -= 2) {
    chr = (i <= 100000)? 1 : 2;
    id = (i % 10 == 0)? ("d" (i % 100000)) : ("v" i);
    print chr, i, id, i, "w" (i % 7);
  }
  print 1, 5, "v6", 1, "x";
  print 3, 5, "v5", 1, "x";
}' > tmp_many.tsv
$1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_many.tsv --make-just-pvar --threads 1 --out plink2_many1
$1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_many.tsv --make-just-pvar --threads 4 --out plink2_many4
diff plink2_many1.pvar plink2_many4.pvar
grep -q 'loaded for 100000 variants\.' plink2_many4.log
grep -q '^Warning: 2 --info-from-cols row keys did not match' plink2_many4.log
awk -F '\t' '!/^#/ && ($2 % 2 == 1) && ($6 != "V=" $2 ";W=w" ($2 % 7)) {bad = 1} !/^#/ && ($2 % 2 == 0) && ($6 != ".") {bad = 1} END {exit bad}' plink2_many4.pvar
# ID-only keys: the duplicated IDs are fine until a row names one.
# (The table only lists odd positions, so no row names a duplicated ID.)
head -n 100001 tmp_many.tsv | cut -f 3- > tmp_many_id.tsv
$1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_many_id.tsv --make-just-pvar --threads 4 --out plink2_many_id
grep -q 'loaded for 100000 variants\.' plink2_many_id.log
(cat tmp_many_id.tsv; printf 'd50\t1\tx\n') > tmp_e.txt
expect_error "Line $(wc -l < tmp_e.txt | tr -d ' ') of tmp_e.txt matches multiple" $1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_e.txt --make-just-pvar --threads 4 --out plink2_err
# The earliest bad line is reported, even when a later block also has one.
awk -F '\t' 'BEGIN {OFS = "\t"} NR == 90000 {$4 = "a;b"} NR == 3 {$4 = "c=d"} 1' tmp_many.tsv > tmp_e.txt
expect_error "Line 3 of tmp_e.txt has a value containing '='" $1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_e.txt --make-just-pvar --threads 4 --out plink2_err
awk -F '\t' 'BEGIN {OFS = "\t"} NR == 90000 {$4 = "a;b"} 1' tmp_many.tsv > tmp_e.txt
expect_error "Line 90000 of tmp_e.txt has a value containing ';'" $1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_e.txt --make-just-pvar --threads 4 --out plink2_err

# 12. Lines too long for a row block (about 1/64 of the workspace; ~9 MiB
#     with --memory 640) are processed by the main thread, in file order.
#     Oversized rows come first, back to back, mid-file, and last; one
#     doesn't match.
awk 'BEGIN {
  OFS = "\t";
  s = "y";
  while (length(s) < 12000000) {
    s = s s;
  }
  print "#CHROM", "POS", "ID", "V";
  for (i = 1; i <= 120000; i++) {
    if ((i == 1) || (i == 2) || (i == 70000) || (i == 120000)) {
      v = s i;
    } else {
      v = "v" i;
    }
    chr = (i <= 100000)? 1 : 2;
    id = (i % 10 == 0)? ("d" (i % 100000)) : ("v" i);
    print chr, i, id, v;
    if (i == 70000) {
      print 1, 5, "nomatch", s;
    }
  }
}' > tmp_huge.tsv
$1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_huge.tsv --make-just-pvar --threads 4 --memory 640 --out plink2_huge
grep -q 'loaded for 120000 variants\.' plink2_huge.log
grep -q '^Warning: 1 --info-from-cols row key did not match' plink2_huge.log
awk -F '\t' '!/^#/ && ($2 <= 120000) {
  v = $6;
  sub(/^V=y*/, "", v);
  if ((v != $2) && (v != "v" $2)) {
    bad = 1;
  }
}
!/^#/ && ($2 > 120000) && ($6 != ".") {
  bad = 1;
}
END {
  exit bad;
}' plink2_huge.pvar
# An error on an oversized row, after a repeated key on an ordinary row.
awk -F '\t' 'BEGIN {OFS = "\t"} NR == 3 {$2 = 1; $3 = "v1"} NR == 70001 {$4 = $4 ";"} 1' tmp_huge.tsv > tmp_e.txt
expect_error 'Line 3 of tmp_e.txt has the same row key' $1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_e.txt --make-just-pvar --threads 4 --memory 640 --out plink2_err
awk -F '\t' 'BEGIN {OFS = "\t"} NR == 70001 {$4 = $4 ";"} 1' tmp_huge.tsv > tmp_e.txt
expect_error "Line 70001 of tmp_e.txt has a value containing ';'" $1/plink2 $2 $3 --pvar tmp_many.pvar --info-from-cols tmp_e.txt --make-just-pvar --threads 4 --memory 640 --out plink2_err
