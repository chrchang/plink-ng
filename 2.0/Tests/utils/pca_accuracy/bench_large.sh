#!/bin/bash
# Usage: bench_large.sh <reference binary> <binary> [<binary> ...]
#   Environment: N (samples, default 50000), M (variants, default 50000),
#   KS (PC counts, default "10 20"), THREADS (default: plink2's default),
#   WORKDIR (default ./work_large).
#
# Timing at a scale where exact PCA is impractical.  The reference binary
# should be a tightly converged build (e.g. built by build.sh with
# EXTRA_CXXFLAGS="-DPCA_APPROX_VEC_TOL=1e-9 -DPCA_APPROX_MAX_PASSES=80"; it is
# run with bulk-tol=1e-7); the other binaries' eigenvalues and
# eigenvectors are compared against it with harness.py's measures (vec/val;
# "var" is not available without the exact top-J eigenpairs).
set -eo pipefail
here=$(cd "$(dirname "$0")" && pwd)
n=${N:-50000}
m=${M:-50000}
ks=${KS:-"10 20"}
work=${WORKDIR:-$here/work_large}
mkdir -p "$work"
data=$work/admix_${n}_${m}
if [[ ! -f $data.bed ]]; then
  "$here/gen_pca_data" "$data" "$n" "$m" 8 0.05 0.002 0.3 0 1
fi
targs=""
if [[ -n $THREADS ]]; then
  targs="--threads $THREADS"
fi
ref=$1
shift
printf "%3s %-24s %6s %6s %8s %6s %10s\n" K binary vec val seconds passes peak_MiB
for k in $ks; do
  "$ref" --bfile "$data" --pca "$k" approx bulk-tol=1e-7 --seed 1 $targs --out "$work/ref_k$k" > /dev/null
  for b in "$@"; do
    label=$(basename "$b")
    out=$work/${label}_k$k
    # /usr/bin/time -l reports peak RSS on macOS; -v on Linux.
    start=$(python3 -c 'import time; print(time.monotonic())')
    if [[ $(uname) == Darwin ]]; then
      /usr/bin/time -l "$b" --bfile "$data" --pca "$k" approx --seed 2 $targs --out "$out" > /dev/null 2> "$out.time"
      rss=$(awk '/maximum resident set size/ { printf "%d", $1 / 1048576 }' "$out.time")
    else
      /usr/bin/time -v "$b" --bfile "$data" --pca "$k" approx --seed 2 $targs --out "$out" > /dev/null 2> "$out.time"
      rss=$(awk -F: '/Maximum resident set size/ { printf "%d", $2 / 1024 }' "$out.time")
    fi
    end=$(python3 -c 'import time; print(time.monotonic())')
    passes=$(grep -o '[0-9]* passes over the data' "$out.log" | cut -d ' ' -f 1 || true)
    passes=${passes:-$((k + 2))}
    errs=$(python3 -c "
import math, sys
sys.path.insert(0, '$here')
from harness import read_eigvecs, dot, log10_or_floor
rv, rl = read_eigvecs('$work/ref_k$k')
v, l = read_eigvecs('$out')
k = len(v)
vec = 0.0
val = 0.0
for i in range(k):
    gaps = [rl[i] - rl[i + 1]] if i + 1 < k else []
    if i:
        gaps.append(rl[i - 1] - rl[i])
    if gaps and min(gaps) / rl[i] >= 0.02:
        vec = max(vec, 1.0 - abs(dot(v[i], rv[i])))
    val = max(val, abs(l[i] - rl[i]) / rl[i])
print('%6.1f %6.1f' % (log10_or_floor(vec), log10_or_floor(val)))
")
    printf "%3d %-24s %s %8.1f %6d %10s\n" "$k" "$label" "$errs" "$(python3 -c "print($end - $start)")" "$passes" "$rss"
  done
done
