#!/bin/bash
# Usage: build.sh [plink2 build dir, default ../../../build_dynamic]
# Builds ./plink2_fullprec (next to this script): identical to the plink2 binary in that
# directory except that plink2_matrix_calc.cc output (.eigenvec, .eigenval, ...)
# has 17 significant digits.
# The build directory must already contain an up-to-date plink2 build.
# EXTRA_CXXFLAGS (environment) is appended when compiling the replaced file.
# OUT (environment) overrides the output path.
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
bdir=$(cd "${1:-$here/../../../build_dynamic}" && pwd)
out=${OUT:-$here/plink2_fullprec}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$bdir"
# Reuse the compile and link commands make would use.
dryrun=$(make -n -B 2>/dev/null)
flags=$(echo "$dryrun" | grep -- '-std=c++' | head -n 1 | sed -e 's/ \.\.\/[^ ]*\.cc//g' -e 's/ -c$//')
for f in plink2_matrix_calc; do
    eval "$flags ${EXTRA_CXXFLAGS:-} -include $here/full_precision.h -Wno-unused-function ../$f.cc -c -o $tmp/$f.o"
done
objs=$(ls *.o | grep -v -e '^plink2_matrix_calc\.o$' | sed "s|^|$bdir/|" | tr "\n" " ")
linkcmd=$(echo "$dryrun" | grep -- '-o plink2' | head -n 1)
linkcmd=$(echo "$linkcmd" | sed -e 's/ [A-Za-z0-9_]*\.o//g' -e "s#-o plink2\"\"#-o $out#" -e "s#-o plink2 #-o $out #")
eval "$linkcmd $objs $tmp/plink2_matrix_calc.o"
echo "built $out"
