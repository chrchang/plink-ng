# Reference implementation of the CNV frequency filters, for checking
# PLINK 1.9's --cnv-freq-... output.  Prints the segments which survive, as
# "FID IID CHR BP1 BP2" lines in .cnv order (or, with mode=counts, those
# fields followed by each segment's --cnv-freq-method2 count).
#
# Variables:
#   cnv, map  .cnv and .cnv.map file names; every segment must cover at least
#             one .cnv.map position, and every sample is assumed to be loaded
#   mode      above, below, incl, excl (--cnv-freq-exclude-above,
#             -exclude-below, --cnv-freq-include-exact, -exclude-exact), or
#             counts
#   k         frequency threshold
#   x         --cnv-freq-overlap value (default method) or --cnv-freq-method2
#             value
#   method2   1 for --cnv-freq-method2

function fails(ct) {
    if (mode == "above") {
        return ct > k
    } else if (mode == "below") {
        return ct < k
    }
    return ct != k
}

BEGIN {
    marker_ct = 0
    while ((getline line < map) > 0) {
        split(line, f, /[ \t]+/)
        marker_ct++
        mchr[marker_ct] = f[1]
        mpos[marker_ct] = f[4] + 0
    }
    close(map)
    seg_ct = 0
    first_line = 1
    while ((getline line < cnv) > 0) {
        split(line, f, /[ \t]+/)
        if (first_line) {
            first_line = 0
            if (f[1] == "FID") {
                continue
            }
        }
        seg_ct++
        sid[seg_ct] = f[1] " " f[2]
        schr[seg_ct] = f[3]
        s1[seg_ct] = f[4] + 0
        s2[seg_ct] = f[5] + 0
    }
    close(cnv)
    if (method2) {
        # quadratic, but the test data are small
        for (i = 1; i <= seg_ct; i++) {
            cnt[i] = 1
        }
        for (i = 1; i <= seg_ct; i++) {
            for (j = i + 1; j <= seg_ct; j++) {
                if ((schr[i] != schr[j]) || (s2[j] < s1[i]) || (s1[j] > s2[i])) {
                    continue
                }
                lo = (s1[i] > s1[j])? s1[i] : s1[j]
                hi = (s2[i] < s2[j])? s2[i] : s2[j]
                ulo = (s1[i] < s1[j])? s1[i] : s1[j]
                uhi = (s2[i] > s2[j])? s2[i] : s2[j]
                if ((hi - lo + 1) / (uhi - ulo + 1) + 1e-6 > x) {
                    cnt[i]++
                    cnt[j]++
                }
            }
        }
        for (i = 1; i <= seg_ct; i++) {
            if (mode == "counts") {
                print sid[i], schr[i], s1[i], s2[i], cnt[i]
                continue
            }
            remove = fails(cnt[i])
            if (mode == "excl") {
                remove = !remove
            }
            if (!remove) {
                print sid[i], schr[i], s1[i], s2[i]
            }
        }
        exit 0
    }
    # segment count at each .cnv.map position
    for (l = 1; l <= marker_ct; l++) {
        cover = 0
        for (i = 1; i <= seg_ct; i++) {
            if ((schr[i] == mchr[l]) && (s1[i] <= mpos[l]) && (s2[i] >= mpos[l])) {
                cover++
            }
        }
        is_region[l] = fails(cover)
    }
    # regions: maximal runs of positions with is_region set, extending to the
    # base before the next position on the chromosome
    region_ct = 0
    for (l = 1; l <= marker_ct; l++) {
        if (!is_region[l]) {
            continue
        }
        if ((l == 1) || (!is_region[l - 1]) || (mchr[l - 1] != mchr[l])) {
            region_ct++
            rchr[region_ct] = mchr[l]
            rstart[region_ct] = mpos[l]
        }
        if ((l < marker_ct) && (mchr[l + 1] == mchr[l])) {
            rend[region_ct] = mpos[l + 1] - 1
        } else {
            rend[region_ct] = mpos[l]
        }
    }
    for (i = 1; i <= seg_ct; i++) {
        hit = 0
        for (r = 1; r <= region_ct; r++) {
            if ((rchr[r] != schr[i]) || (rend[r] < s1[i]) || (rstart[r] > s2[i])) {
                continue
            }
            lo = (s1[i] > rstart[r])? s1[i] : rstart[r]
            hi = (s2[i] < rend[r])? s2[i] : rend[r]
            if ((hi - lo + 1) / (s2[i] - s1[i] + 1) + 1e-6 >= x) {
                hit = 1
                break
            }
        }
        if (mode == "excl") {
            hit = !hit
        }
        if (!hit) {
            print sid[i], schr[i], s1[i], s2[i]
        }
    }
}
