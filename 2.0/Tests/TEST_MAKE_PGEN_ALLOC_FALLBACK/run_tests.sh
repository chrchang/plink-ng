#!/bin/bash

# When MakePgenRobust()'s parallel workspace doesn't fit, it first drops
# worker-side raw loading, then drops to a single thread, then fails.
# --debug make-pgen-alloc-fails= forces those fallbacks (after a full
# allocation, so the retry must cope with whatever the discarded attempt
# left behind); the output must be identical, until the final fallback
# fails with an out-of-memory error.
#
# The weekly workflow sets PLINK2_FULL_TESTS=1 to sweep more thread counts.

set -exo pipefail

plink2="$1/plink2 $2"

threads="8"
if [[ -n "$PLINK2_FULL_TESTS" ]]; then
  threads="3 4 8"
fi

python3 ../TEST_MULTIDOSAGE_WRITER/vcf_multiallelic_dosage_gen.py tmp_v.vcf 11 120 600
$plink2 --vcf tmp_v.vcf dosage=DS --make-pgen --out tmp_d > /dev/null
awk 'NR > 1 && NR % 3' tmp_d.psam | cut -f 1 > tmp_keep.txt
tail -n +2 tmp_d.psam | cut -f 1 | sort -r > tmp_order.txt

expect_nomem() {
  if $plink2 "$@" > /dev/null; then
    echo "expected an out-of-memory error"
    exit 1
  fi
  grep -q "Error: Out of memory" tmp_cap.log
}

for spec in plain:"--make-pgen" keep:"--keep tmp_keep.txt --make-pgen" split:"--make-pgen multiallelics=-" isort:"--indiv-sort f tmp_order.txt --make-pgen" erase:"--dosage-erase-threshold 0.1 --make-pgen"; do
  name=${spec%%:*}
  for t in $threads; do
    $plink2 --pfile tmp_d ${spec#*:} --threads $t --out tmp_ref_$name > /dev/null
    for f in 1 2; do
      $plink2 --pfile tmp_d ${spec#*:} --threads $t --debug make-pgen-alloc-fails=$f --out tmp_cap > /dev/null
      for ext in pgen pvar psam; do
        cmp tmp_ref_$name.$ext tmp_cap.$ext
      done
    done
    expect_nomem --pfile tmp_d ${spec#*:} --threads $t --debug make-pgen-alloc-fails=3 --out tmp_cap
  done
done

# Single-threaded, the first fallback is already the last.
expect_nomem --pfile tmp_d --make-pgen multiallelics=- --threads 1 --debug make-pgen-alloc-fails=1 --out tmp_cap
