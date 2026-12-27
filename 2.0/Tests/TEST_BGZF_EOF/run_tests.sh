#!/bin/bash

# BGZF files are supposed to end with an empty block.  --vcf/--bcf must warn
# when it's missing, since that's the only sign of truncation at a block
# boundary, and must not warn otherwise.

set -exo pipefail

$1/plink2 $2 $3 --dummy 100 5000 --seed 1 --export vcf bgz --out tmp_data
$1/plink2 $2 $3 --vcf tmp_data.vcf.gz --export bcf --out tmp_data
$1/plink2 $2 $3 --dummy 5 10 --seed 1 --export vcf bgz --out tmp_small
$1/plink2 $2 $3 --vcf tmp_small.vcf.gz --export bcf --out tmp_small

# *_noeof: only the last (empty) block removed.
python3 -c "
import struct
for prefix in ('tmp_data', 'tmp_small'):
    for ext in ('vcf.gz', 'bcf'):
        raw = open(prefix + '.' + ext, 'rb').read()
        ends = [0]
        while ends[-1] < len(raw):
            ends.append(ends[-1] + 1 + struct.unpack('<H', raw[ends[-1] + 16:ends[-1] + 18])[0])
        assert ends[-1] == len(raw) and ends[-1] - ends[-2] == 28
        open(prefix + '_noeof.' + ext, 'wb').write(raw[:ends[-2]])
        # An empty block that isn't at the end doesn't count.
        mid = ends[(len(ends) - 2) // 2]
        open(prefix + '_mid.' + ext, 'wb').write(raw[:mid] + raw[-28:] + raw[mid:ends[-2]])
        open(prefix + '_midok.' + ext, 'wb').write(raw[:mid] + raw[-28:] + raw[mid:])
"

# threads=1 and threads=6 result in different numbers of decompressor threads.
for t in 1 2 6; do
    for prefix in tmp_data tmp_small; do
        for f in vcf bcf; do
            ext=$f
            if [ $f = vcf ]; then
                ext=vcf.gz
            fi
            for variant in "" _midok; do
                $1/plink2 $2 $3 --threads $t --$f $prefix$variant.$ext --make-pgen --out tmp_ok 2> tmp_err.txt
                if grep -q "end-of-file marker" tmp_err.txt; then
                    exit 1
                fi
            done
            for variant in _noeof _mid; do
                $1/plink2 $2 $3 --threads $t --$f $prefix$variant.$ext --make-pgen --out tmp_warn 2> tmp_err.txt
                grep -q "Warning: --$f file is missing the usual BGZF end-of-file marker" tmp_err.txt
                # still imported
                cmp tmp_ok.pgen tmp_warn.pgen
            done
        done
    done
done

# Not BGZF: no warning.
gzip -dc tmp_small.vcf.gz > tmp_plain.vcf
gzip -c tmp_plain.vcf > tmp_plain.vcf.gz
for x in tmp_plain.vcf tmp_plain.vcf.gz; do
    $1/plink2 $2 $3 --vcf $x --make-pgen --out tmp_ok 2> tmp_err.txt
    if grep -q "end-of-file marker" tmp_err.txt; then
        exit 1
    fi
done
