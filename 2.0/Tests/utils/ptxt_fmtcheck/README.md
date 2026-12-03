# ptxt_fmtcheck

Checks `FormatNum()` in `2.0/utils/ptxt/ptxt.cc`, the correctly rounded
`%.<prec>g` formatter behind `ptxt print`, which gets its digits from fpfmt
(`2.0/fpfmt/`). At precisions 1–17 the output must match printf. At
precision 0 (shortest round trip) it must read back as the same double, no
shorter decimal may read back, and it must match printf at its own length
whenever printf's value reads back too. Inputs are random bit patterns,
short decimals, exact binary fractions, powers of 2 and their neighbors
(including denormals), and values on or within 2 ulps of a decimal tie. It
also times `FormatNum()` and printf.

```
make check            # about 20 seconds on an M2 Pro; exits 1 on any mismatch
make check N=300000   # quicker
```

The Makefile extracts the formatter from `ptxt.cc` at build time, so the
harness always tests the current code. Run it after changing `FormatNum()`,
`LayoutG()` or `2.0/fpfmt/`. The printf comparison assumes a correctly
rounding libc for non-integral values (glibc and macOS both qualify;
integral values are skipped, since ptxt prints those as integers).

Last result (M2 Pro, N=3000000): 49,625,819 non-integral values, no
mismatches; `FormatNum()` 12.5 ns at `%.6g`, 17.6 ns at `%.17g`, 18.9 ns
shortest; snprintf `%.6g` 100.6 ns.
