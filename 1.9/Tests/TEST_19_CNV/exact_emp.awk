# Checks the EMP1 (and, for the positional and regional tests, EMP2) columns
# of a PLINK 1.9 CNV .mperm file against the exact permutation distribution,
# obtained by enumerating every relabeling.  All statistics are recomputed
# here from the .fam/.cnv/.cnv.map/region files, independently of PLINK.
#
# Variables:
#   mode     pos (--cnv-test, case/control), qtpos (--cnv-test, QT), region
#            (--cnv-test-region), or burden (--cnv-indiv-perm)
#   sided    1 or 2
#   window   --cnv-test-window size in bp (0 = none)
#   fam, cnv, map, mperm: file names
#   genes    region list ("" = none); regions intersect segments inclusively
#   clst     cluster file ("" = no --within).  Case/control labels are
#            shuffled within clusters with 2+ phenotyped members; other
#            samples keep their labels.  (qtpos does not support clusters.)
#   nperm    number of permutations behind the .mperm file
#   z        tolerance, in standard errors
#
# EMP1 is compared against the exact mid-p value (PLINK 1.9 counts ties as
# half-successes), and EMP2 against the exact P(max statistic >= observed).
# Exits with status 1 on a mismatch.
#
# The positional and regional tests count samples, not segments: a position
# is covered by a sample if any of its segments (extended by window bp on
# each side of [BP1, BP2]) covers it, and a region is hit by a sample if any
# of its segments intersects the region.  A QT position covered by every
# sample or by none has no statistic: it must be reported as NA, and it
# doesn't contribute to max(T).

function abs(x) {
    return (x < 0)? -x : x
}

function cc_eval(store,   l, s, r, i, a, u, t, ta, tu, g, stat_ct) {
    if (mode == "pos") {
        for (l = 1; l <= marker_ct; l++) {
            A[l] = 0
            U[l] = 0
        }
        for (i = 1; i <= pair_ct; i++) {
            if (lab[pair_samp[i]]) {
                A[pair_pos[i]]++
            } else {
                U[pair_pos[i]]++
            }
        }
        for (l = 1; l <= marker_ct; l++) {
            cur[l] = chisq(A[l], U[l])
        }
        stat_ct = marker_ct
    } else if (mode == "region") {
        for (r = 1; r <= region_ct; r++) {
            a = 0
            for (i = 1; i <= region_samp_ct[r]; i++) {
                a += lab[region_samp[r, i]]
            }
            cur[r] = chisq(a, region_samp_ct[r] - a)
        }
        stat_ct = region_ct
    } else {
        for (g = 0; g <= 1; g++) {
            n_g[g] = 0
            carr[g] = 0
            segs[g] = 0
            kbs[g] = 0
            kbavg[g] = 0
            gcts[g] = 0
            gcarr[g] = 0
            gdens[g] = 0
        }
        for (t = 1; t <= test_ct; t++) {
            g = lab[t]
            n_g[g]++
            if (!samp_seg[t]) {
                continue
            }
            carr[g]++
            segs[g] += samp_seg[t]
            kbs[g] += samp_kb[t]
            kbavg[g] += samp_kb[t] / samp_seg[t]
            gcts[g] += samp_gct[t]
            gcarr[g] += (samp_gct[t] > 0)
            if (samp_kb[t] > 0) {
                gdens[g] += samp_gct[t] / samp_kb[t]
            }
        }
        for (g = 0; g <= 1; g++) {
            c = carr[g]? carr[g] : 1
            res[g, 1] = segs[g] / n_g[g]
            res[g, 2] = carr[g] / n_g[g]
            res[g, 3] = kbs[g] / c
            res[g, 4] = kbavg[g] / c
            res[g, 5] = gcts[g] / n_g[g]
            res[g, 6] = gcarr[g] / n_g[g]
            res[g, 7] = gdens[g] / c
        }
        stat_ct = (genes != "")? 7 : 4
        for (i = 1; i <= stat_ct; i++) {
            cur[i] = res[1, i] - res[0, i]
            if (sided == 2) {
                cur[i] = abs(cur[i])
            }
        }
    }
    return stat_ct
}

function chisq(a, u,   a0, u0, tot, ea, eu, ea0, eu0, x) {
    a0 = tot_aff - a
    u0 = tot_unaff - u
    tot = tot_aff + tot_unaff
    ea = tot_aff * (a + u) / tot
    eu = tot_unaff * (a + u) / tot
    if ((ea == 0) && (eu == 0)) {
        return 0
    }
    if ((sided == 1) && (a * tot_unaff < u * tot_aff)) {
        return 0
    }
    ea0 = tot_aff * (a0 + u0) / tot
    eu0 = tot_unaff * (a0 + u0) / tot
    if ((ea0 == 0) || (eu0 == 0)) {
        # PLINK 1.07 zeroes non-finite statistics
        return 0
    }
    x = (a - ea) * (a - ea) / ea + (a0 - ea0) * (a0 - ea0) / ea0 + (u - eu) * (u - eu) / eu + (u0 - eu0) * (u0 - eu0) / eu0
    return x
}

function qt_eval(   l, i, m1, m0, k, x) {
    for (l = 1; l <= marker_ct; l++) {
        psum[l] = 0
    }
    for (i = 1; i <= pair_ct; i++) {
        psum[pair_pos[i]] += ph[pair_samp[i]]
    }
    for (l = 1; l <= marker_ct; l++) {
        k = test_ct - cover[l]
        if ((!cover[l]) || (!k)) {
            cur[l] = 0
            continue
        }
        m1 = psum[l] / cover[l]
        m0 = (pheno_tot - psum[l]) / k
        x = m1 - m0
        if (sided == 1) {
            if (x < 0) {
                x = 0
            }
        } else {
            x = abs(x)
        }
        cur[l] = x
    }
    return marker_ct
}

function tally(stat_ct,   i, mx) {
    mx = 0
    for (i = 1; i <= stat_ct; i++) {
        if (cur[i] > orig[i] + EPS) {
            gt[i]++
        } else if (cur[i] > orig[i] - EPS) {
            tie[i]++
        }
        if (cur[i] > mx) {
            mx = cur[i]
        }
    }
    for (i = 1; i <= stat_ct; i++) {
        if (mx > orig[i] - EPS) {
            maxge[i]++
        }
    }
    relabel_ct++
}

# Enumerates all case-label assignments within the permutable clusters which
# preserve each cluster's case count.
function cc_enum(ci, pos, rem,   m, sz) {
    if (ci > perm_cl_ct) {
        tally(cc_eval())
        return
    }
    sz = cl_size[ci]
    if (pos > sz) {
        cc_enum(ci + 1, 1, cl_cases[ci + 1])
        return
    }
    m = cl_member[ci, pos]
    if (rem == 0) {
        lab[m] = 0
        cc_enum(ci, pos + 1, 0)
        return
    }
    if (sz - pos + 1 == rem) {
        lab[m] = 1
        cc_enum(ci, pos + 1, rem - 1)
        return
    }
    lab[m] = 1
    cc_enum(ci, pos + 1, rem - 1)
    lab[m] = 0
    cc_enum(ci, pos + 1, rem)
}

BEGIN {
    EPS = 0.000000000931322574615478515625
    # samples
    test_ct = 0
    while ((getline line < fam) > 0) {
        split(line, f, /[ \t]+/)
        key = f[1] "\t" f[2]
        p = f[6]
        if ((p == -9) || ((mode != "qtpos") && (p == 0))) {
            continue
        }
        test_ct++
        tidx[key] = test_ct
        if (mode == "qtpos") {
            ph[test_ct] = p + 0
            pheno_tot += p
        } else {
            lab[test_ct] = (p == 2)
            orig_lab[test_ct] = lab[test_ct]
            if (p == 2) {
                tot_aff++
            } else {
                tot_unaff++
            }
        }
    }
    close(fam)
    # .cnv.map (assumed sorted)
    marker_ct = 0
    while ((getline line < map) > 0) {
        split(line, f, /[ \t]+/)
        marker_ct++
        mchr[marker_ct] = f[1]
        mpos[marker_ct] = f[4] + 0
    }
    close(map)
    # regions, deduplicated on (chr, start, stop), sorted like PLINK
    region_ct = 0
    if (genes != "") {
        while ((getline line < genes) > 0) {
            split(line, f, /[ \t]+/)
            rk = f[1] " " f[2] " " f[3]
            if (rk in seen_region) {
                continue
            }
            seen_region[rk] = 1
            region_ct++
            rchr[region_ct] = f[1] + 0
            rstart[region_ct] = f[2] + 0
            rstop[region_ct] = f[3] + 0
        }
        close(genes)
        # insertion sort by (chr, start, stop)
        for (i = 2; i <= region_ct; i++) {
            c1 = rchr[i]; s1 = rstart[i]; e1 = rstop[i]
            j = i - 1
            while ((j >= 1) && ((rchr[j] > c1) || ((rchr[j] == c1) && ((rstart[j] > s1) || ((rstart[j] == s1) && (rstop[j] > e1)))))) {
                rchr[j + 1] = rchr[j]; rstart[j + 1] = rstart[j]; rstop[j + 1] = rstop[j]
                j--
            }
            rchr[j + 1] = c1; rstart[j + 1] = s1; rstop[j + 1] = e1
        }
    }
    # segments of phenotyped samples which cover a .cnv.map position
    seg_ct = 0
    first_line = 1
    while ((getline line < cnv) > 0) {
        n_f = split(line, f, /[ \t]+/)
        if (f[1] == "") {
            # leading whitespace
            for (i = 1; i < n_f; i++) {
                f[i] = f[i + 1]
            }
        }
        if (first_line) {
            first_line = 0
            if (f[1] == "FID") {
                continue
            }
        }
        key = f[1] "\t" f[2]
        if (!(key in tidx)) {
            continue
        }
        chr = f[3]
        bp1 = f[4] + 0
        bp2 = f[5] + 0
        lo = 0
        hi = 0
        for (l = 1; l <= marker_ct; l++) {
            if ((mchr[l] == chr) && (mpos[l] >= bp1) && (mpos[l] <= bp2)) {
                if (!lo) {
                    lo = l
                }
                hi = l
            }
        }
        if (!lo) {
            continue
        }
        seg_ct++
        t = tidx[key]
        # (sample, position) coverage pairs, each recorded once
        for (l = 1; l <= marker_ct; l++) {
            if ((mchr[l] == chr) && (mpos[l] >= bp1 - window) && (mpos[l] <= bp2 + window) && (!((t, l) in covered))) {
                covered[t, l] = 1
                pair_ct++
                pair_samp[pair_ct] = t
                pair_pos[pair_ct] = l
                cover[l]++
            }
        }
        samp_seg[t]++
        samp_kb[t] += (bp2 - bp1) / 1000
        for (r = 1; r <= region_ct; r++) {
            if ((rchr[r] == chr) && (rstart[r] <= bp2) && (rstop[r] >= bp1)) {
                samp_gct[t]++
                if (!((r, t) in region_hit)) {
                    region_hit[r, t] = 1
                    region_samp[r, ++region_samp_ct[r]] = t
                }
            }
        }
    }
    close(cnv)
    if (mode == "qtpos") {
        stat_ct = qt_eval()
        for (i = 1; i <= stat_ct; i++) {
            orig[i] = cur[i]
        }
        # Heap's algorithm over all test_ct! phenotype orders
        for (i = 1; i <= test_ct; i++) {
            hc[i] = 1
        }
        tally(qt_eval())
        i = 2
        while (i <= test_ct) {
            if (hc[i] < i) {
                if (i % 2) {
                    j = 1
                } else {
                    j = hc[i]
                }
                x = ph[j]; ph[j] = ph[i]; ph[i] = x
                tally(qt_eval())
                hc[i]++
                i = 2
            } else {
                hc[i] = 1
                i++
            }
        }
    } else {
        stat_ct = cc_eval()
        for (i = 1; i <= stat_ct; i++) {
            orig[i] = cur[i]
        }
        # permutation clusters
        perm_cl_ct = 0
        if (clst != "") {
            while ((getline line < clst) > 0) {
                split(line, f, /[ \t]+/)
                key = f[1] "\t" f[2]
                if (key in tidx) {
                    cname = f[3]
                    if (!(cname in cl_idx)) {
                        cl_idx[cname] = ++all_cl_ct
                    }
                    ci = cl_idx[cname]
                    all_cl_members[ci, ++all_cl_size[ci]] = tidx[key]
                }
            }
            close(clst)
            for (ci = 1; ci <= all_cl_ct; ci++) {
                if (all_cl_size[ci] < 2) {
                    continue
                }
                perm_cl_ct++
                cl_size[perm_cl_ct] = all_cl_size[ci]
                for (i = 1; i <= all_cl_size[ci]; i++) {
                    cl_member[perm_cl_ct, i] = all_cl_members[ci, i]
                }
            }
        } else {
            perm_cl_ct = 1
            cl_size[1] = test_ct
            for (i = 1; i <= test_ct; i++) {
                cl_member[1, i] = i
            }
        }
        for (ci = 1; ci <= perm_cl_ct; ci++) {
            cl_cases[ci] = 0
            for (i = 1; i <= cl_size[ci]; i++) {
                cl_cases[ci] += orig_lab[cl_member[ci, i]]
            }
        }
        cc_enum(1, 1, cl_cases[1])
    }
    # compare with the .mperm file
    row = 0
    bad = 0
    max_z = 0
    emp1_col = (mode == "burden")? 2 : ((mode == "region")? 3 : 4)
    while ((getline line < mperm) > 0) {
        n_f = split(line, f, /[ \t]+/)
        if (f[1] == "") {
            for (i = 1; i < n_f; i++) {
                f[i] = f[i + 1]
            }
        }
        if ((f[1] == "CHR") || (f[1] == "TEST")) {
            continue
        }
        row++
        if ((mode == "qtpos") && ((!cover[row]) || (cover[row] == test_ct))) {
            # undefined statistic
            if ((f[emp1_col] != "NA") || (f[emp1_col + 1] != "NA")) {
                bad++
                print "row " row ": expected NA EMP1/EMP2 (position covered by every sample or none)" > "/dev/stderr"
            }
            undef_ct++
            continue
        }
        p1 = (gt[row] + 0.5 * tie[row]) / relabel_ct
        tol = z * sqrt(p1 * (1 - p1) / nperm) + 2 / (nperm + 1)
        d = abs(f[emp1_col] - p1)
        if (d > tol) {
            bad++
            if (bad <= 5) {
                print "EMP1 mismatch, row " row ": " f[emp1_col] " vs exact " p1 > "/dev/stderr"
            }
        }
        if (mode != "burden") {
            p2 = maxge[row] / relabel_ct
            tol = z * sqrt(p2 * (1 - p2) / nperm) + 2 / (nperm + 1)
            d = abs(f[emp1_col + 1] - p2)
            if (d > tol) {
                bad++
                if (bad <= 5) {
                    print "EMP2 mismatch, row " row ": " f[emp1_col + 1] " vs exact " p2 > "/dev/stderr"
                }
            }
        }
    }
    close(mperm)
    if (row != stat_ct) {
        print "row count mismatch: " row " rows vs " stat_ct " statistics" > "/dev/stderr"
        exit 1
    }
    # guard against vacuous checks
    nontrivial = 0
    for (i = 1; i <= stat_ct; i++) {
        if ((mode == "qtpos") && ((!cover[i]) || (cover[i] == test_ct))) {
            continue
        }
        p1 = (gt[i] + 0.5 * tie[i]) / relabel_ct
        if ((p1 > 0.005) && (p1 < 0.95)) {
            nontrivial++
        }
    }
    if (!nontrivial) {
        print "no statistic has an exact p-value in (0.005, 0.95)" > "/dev/stderr"
        exit 1
    }
    exit (bad > 0)
}
