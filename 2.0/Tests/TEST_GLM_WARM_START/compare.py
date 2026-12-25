#!/usr/bin/env python3
"""Usage: compare.py <double-precision .glm file> <single-precision .glm file>

Verifies that every regression succeeded, with matching BETA and SE.
"""
import sys


def load(fname):
    with open(fname) as f:
        header = f.readline().lstrip('#').split()
        return [dict(zip(header, line.split())) for line in f]


rows1 = load(sys.argv[1])
rows2 = load(sys.argv[2])
assert rows1 and len(rows1) == len(rows2)
fail_ct = 0
for r1, r2 in zip(rows1, rows2):
    assert r1['ID'] == r2['ID']
    ok = r1['ERRCODE'] == '.' and r2['ERRCODE'] == '.'
    if ok:
        se_name = 'SE' if 'SE' in r1 else 'LOG(OR)_SE'
        se = float(r1[se_name])
        ok = (abs(float(r1['BETA']) - float(r2['BETA'])) < 0.002 * se and
              abs(float(r2[se_name]) - se) < 0.002 * se)
    if not ok:
        print('mismatch:', r1, r2)
        fail_ct += 1
if fail_ct:
    print('%d/%d mismatches' % (fail_ct, len(rows1)))
    sys.exit(1)
