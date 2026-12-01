#!/bin/bash

# --dosage-erase-threshold on phased dosages (see plink2_help.cc).  With
# x_j = twice haplotype j's ALT dosage and t = the threshold, a biallelic
# phased dosage is erased iff
#   |x_1 - r_1| + |x_2 - r_2| <= 2t
# for some integers r_1, r_2 of equal parity.  This reduces to the unphased
# rule for h|h, phased haploid calls, and implicit dosage-phase (0|d), and
# treats e.g. 0.498|0.499 like an unphased 0.997.
#
# Each case is imported from VCF (HDS, or DS for implicit dosage-phase), BCF,
# and (where expressible) 16-bit .bgen, both alone and next to a record that
# forces the dosage + dosage-phase path; the importers' scan passes must agree
# with conversion.  The VCF import is also re-done without
# --dosage-erase-threshold, followed by --make-pgen --dosage-erase-threshold,
# which must give the same result.
#
# Expected output (sample m's GT:DS:HDS after --export vcf-dosage=HDS-force),
# or KEEP when the dosage must survive (non-integer HDS).

set -exo pipefail

# id chrom pos threshold m-entry(VCF) bgen? expected
cat > tmp_cases.txt << 'CASES'
a 1 100 0.05 0|0:0.498,0.498 y 0/1:1:0.5,0.5
b 1 101 0.05 0|0:0.498,0.499 y 0/1:1:0.5,0.5
c 1 102 0.05 0|0:0.49,0.02 y KEEP
d 1 103 0.05 0|0:0.01,0.97 y 0|1:1:0,1
e 1 104 0.05 0|0:0,0.04 y 0/0:0:0,0
f 1 105 0.05 0|0:0.03,0.03 y KEEP
g 1 106 0.05 0|1:0.97 n 0|1:1:0,1
h 1 107 0.05 0|0:0.97,0.01 y 1|0:1:1,0
x X 5000000 0.05 0:0.498 y 0/1:1:0.5
y X 5000001 0.05 0:0.47 y KEEP
z MT 300 0.05 0:0.498 y 0/1:1:0.5
i 1 200 0.45 0|0:0.02,0.6 y 0|1:1:0,1
j 1 201 0.45 0|0:0.2,0.2 y 0/0:0:0,0
k 1 202 0.45 0|0:0.05,0.45 y KEEP
l 1 203 0.45 0|0:0.3,0.3 y 0/1:1:0.5,0.5
CASES

printf '#IID\tSEX\nm\t1\nf\t2\n' > tmp.psam
printf 'ID_1 ID_2 missing sex\n0 0 0 D\nm m 0 1\nf f 0 2\n' > tmp.sample

# $1: output name, $2: case ID, $3: 1 to add the forcing record
write_vcf() {
    {
        printf '##fileformat=VCFv4.3\n##contig=<ID=1,length=1000000>\n##contig=<ID=X,length=156040895>\n##contig=<ID=MT,length=16569>\n'
        printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        printf '##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">\n'
        printf '##FORMAT=<ID=HDS,Number=.,Type=Float,Description="Haplotype dosages">\n'
        printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tm\tf\n'
        if [ $3 = 1 ]; then
            printf '1\t50\tforce\tA\tC\t.\t.\t.\tGT:HDS\t0|1:0.2,0.3\t0|0:0,0\n'
        fi
        awk -v id=$2 '$1 == id {
            if ($5 ~ /^0\|1:[0-9.]*$/) {
                fmt = "GT:DS"; fv = "0|0:0"
            } else if ($2 == "1") {
                fmt = "GT:HDS"; fv = "0|0:0,0"
            } else {
                # male haploid; female diploid on chrX, haploid on chrMT
                fmt = "GT:HDS"; fv = ($2 == "X")? "0|0:0,0" : "0:0"
            }
            printf "%s\t%s\t%s\tA\tC\t.\t.\t.\t%s\t%s\t%s\n", $2, $3, $1, fmt, $5, fv
        }' tmp_cases.txt
    } > $1
}

# 16-bit .bgen; stored value = P(haplotype carries REF), with ref-first.
write_bgen() {
    python3 - "$@" << 'PY'
import os, sys
sys.path.insert(0, os.path.join("..", "utils"))
import bgen_writer
out, cid, force = sys.argv[1:4]
d = 65535
def q(alt):
    return round((1 - alt) * d)
def var(chrom, pos, vid, ploidy, numers):
    return {"chrom": chrom, "pos": pos, "varid": vid, "rsid": vid,
            "alleles": ["A", "C"], "phased": True, "ploidy": ploidy,
            "missing": [False] * len(ploidy), "numers": numers}
recs = []
if force == "1":
    recs.append(var("1", 50, "force", [2, 2], [[q(0.2), q(0.3)], [d, d]]))
for line in open("tmp_cases.txt"):
    f = line.split()
    if f[0] != cid:
        continue
    hap = [q(float(x)) for x in f[4].split(":")[1].split(",")]
    if f[1] == "1":
        ploidy = [2, 2]
    elif f[1] == "X":
        ploidy = [1, 2]
    else:
        ploidy = [1, 1]
    recs.append(var(f[1], int(f[2]), f[0], ploidy, [hap, [d] * ploidy[1]]))
bgen_writer.write_bgen(out, ["m", "f"], recs, 2, 16, "zlib", embed_ids=False)
PY
}

# Prints the case's GT:DS:HDS for sample m.  Hom separators depend on whether
# anything else in the file is phased, so they're normalized.
summarize() {
    $1/plink2 $2 $3 --pfile $4 --export vcf vcf-dosage=HDS-force --out $4_e > /dev/null
    grep -v '^#' $4_e.vcf | awk -v v=$5 '$3 == v {print $10}' | sed -e 's/^0|0/0\/0/' -e 's/^1|1/1\/1/'
}

while read cid chrom pos thresh entry has_bgen expected; do
    opts="--dosage-erase-threshold $thresh"
    if [ $thresh = 0.45 ]; then
        opts="--hard-call-threshold 0.45 $opts"
    fi
    fmts="vcf bcf"
    if [ $has_bgen = y ]; then
        fmts="$fmts bgen"
    fi
    for f in 0 1; do
        write_vcf tmp_${cid}_$f.vcf $cid $f
        python3 ../utils/vcf_to_bcf.py tmp_${cid}_$f.vcf tmp_${cid}_$f.bcf
        if [ $has_bgen = y ]; then
            write_bgen tmp_${cid}_$f.bgen $cid $f
        fi
        for fmt in $fmts; do
            if [ $fmt = bgen ]; then
                src="--bgen tmp_${cid}_$f.bgen ref-first --sample tmp.sample"
            else
                src="--$fmt tmp_${cid}_$f.$fmt dosage=HDS --psam tmp.psam"
                if [ $cid = g ]; then
                    src="--$fmt tmp_${cid}_$f.$fmt dosage=DS --psam tmp.psam"
                fi
            fi
            $1/plink2 $2 $3 $src $opts --make-pgen --out tmp_${cid}_${fmt}_$f
            summarize $1 "$2" "$3" tmp_${cid}_${fmt}_$f $cid > tmp_${cid}_${fmt}_$f.txt
            if [ $fmt != bgen ]; then
                # --make-pgen --dosage-erase-threshold on an unerased import
                $1/plink2 $2 $3 ${src} ${opts%--dosage-erase-threshold*} --make-pgen --out tmp_${cid}_${fmt}_${f}_raw
                $1/plink2 $2 $3 --pfile tmp_${cid}_${fmt}_${f}_raw $opts --make-pgen --out tmp_${cid}_${fmt}_${f}_re
                summarize $1 "$2" "$3" tmp_${cid}_${fmt}_${f}_re $cid > tmp_${cid}_${fmt}_${f}_re.txt
                diff tmp_${cid}_${fmt}_$f.txt tmp_${cid}_${fmt}_${f}_re.txt
            fi
        done
    done
    for fmt in $fmts; do
        diff tmp_${cid}_vcf_0.txt tmp_${cid}_${fmt}_0.txt
        diff tmp_${cid}_${fmt}_0.txt tmp_${cid}_${fmt}_1.txt
    done
    if [ "$expected" = KEEP ]; then
        # some HDS value must be non-integer
        awk -F: '{n = split($3, h, ","); for (i = 1; i <= n; ++i) if (h[i] != int(h[i])) exit 0; exit 1}' tmp_${cid}_vcf_0.txt
    else
        echo "$expected" | diff - tmp_${cid}_vcf_0.txt
    fi
done < tmp_cases.txt
