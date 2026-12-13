#!/usr/bin/env python3
import pgenlib
import numpy as np
import base64
import csv
import os
import pytest
import random
import string

@pytest.mark.parametrize("reader", [pgenlib.PgenReader, pgenlib.PvarReader])
@pytest.mark.parametrize("path_kind", ["str", "bytes", "cloud"])
def test_s3a_path_normalization(reader, path_kind, monkeypatch):
    monkeypatch.setenv("AWS_ENDPOINT_URL_S3", "http://127.0.0.1:1")
    monkeypatch.setenv("AWS_NO_SIGN_REQUEST", "1")
    monkeypatch.setenv("AWS_EC2_METADATA_DISABLED", "true")
    path = "s3a://pgenlib-missing-fixture/missing"
    if path_kind == "bytes":
        path = path.encode("utf-8")
    elif path_kind == "cloud":
        class CloudPath:
            protocol = "s3a"
            storage_options = {"anon": True, "endpoint_url": "http://127.0.0.1:1"}

            def __str__(self):
                return "s3a://pgenlib-missing-fixture/missing"

        path = CloudPath()
    with pytest.raises(RuntimeError, match=r"s3://pgenlib-missing-fixture/missing|127[.]0[.]0[.]1") as error:
        reader(path)
    assert "s3a://" not in str(error.value)


def generate_unphased_biallelic_test_genotypes(nsample, nvariant):
    geno_buf = np.zeros([nvariant, nsample], dtype=np.int8)
    for vidx in range(nvariant):
        approx_freq = 0.0
        if random.randrange(2) == 0:
            approx_freq = random.random() * 0.05
        else:
            approx_freq = random.random()
        # This sampling procedure is expected to be inaccurate for larger
        # values of approx_freq, but that doesn't matter.
        one_attempts = int(2 * approx_freq * nvariant)
        for i in range(one_attempts):
            geno_buf[vidx][random.randrange(nsample)] = 1
        two_attempts = int(approx_freq * approx_freq * nvariant)
        for i in range(two_attempts):
            geno_buf[vidx][random.randrange(nsample)] = 2

        # Throw in some missing genotypes.
        while True:
            if random.randrange(2) == 0:
                break
            geno_buf[vidx][random.randrange(nsample)] = -9

    if nvariant >= 3:
        all_alt_vidx = random.randrange(nvariant)
        geno_buf[all_alt_vidx].fill(2)
        all_missing_vidx = random.randrange(nvariant - 1)
        if all_missing_vidx >= all_alt_vidx:
            all_missing_vidx = all_missing_vidx + 1
        geno_buf[all_missing_vidx].fill(-9)

    return geno_buf


def assert_alleles(want_geno, a0, a1):
    if want_geno == -9:
        assert (a0 == -9) and (a1 == -9)
    elif want_geno == 0:
        assert (a0 == 0) and (a1 == 0)
    elif want_geno == 1:
        assert (a0 == 0) and (a1 == 1)
    else:
        assert (want_geno == 2)
        assert (a0 == 1) and (a1 == 1)


def check_unphased_biallelic_read_concordance(r, raw_nsample, nvariant, test_genotypes, sample_subset):
    want_genotypes = test_genotypes
    cur_nsample = raw_nsample
    if sample_subset is not None:
        cur_nsample = len(sample_subset)
        want_genotypes = np.empty([nvariant, cur_nsample], dtype=np.int8)
        for vidx in range(nvariant):
            for i in range(cur_nsample):
                want_genotypes[vidx][i] = test_genotypes[vidx][sample_subset[i]]
    assert raw_nsample == r.get_raw_sample_ct()
    assert nvariant == r.get_variant_ct()

    got_genotypes = np.empty([cur_nsample], np.int8)
    vidx = random.randrange(nvariant)
    r.read(vidx, got_genotypes)
    assert np.array_equal(got_genotypes, want_genotypes[vidx])
    r.read(vidx, got_genotypes, allele_idx=0)
    for i in range(cur_nsample):
        assert ((got_genotypes[i] == -9) and (want_genotypes[vidx][i] == -9)) or (got_genotypes[i] == 2 - want_genotypes[vidx][i])

    got_acodes = np.empty([2 * cur_nsample], np.int32)
    vidx = random.randrange(nvariant)
    r.read_alleles(vidx, got_acodes)
    for i in range(cur_nsample):
        assert_alleles(want_genotypes[vidx][i], got_acodes[2*i], got_acodes[2*i+1])

    tmp_nvariant = 0
    if nvariant > 258:
        tmp_nvariant = random.randrange(258, nvariant)
    else:
        tmp_nvariant = random.randrange(1, nvariant + 1)
    vidx_start = 0
    if nvariant > tmp_nvariant:
        vidx_start = random.randrange(nvariant - tmp_nvariant)
    vidx_end = vidx_start + tmp_nvariant
    vidx_list = np.asarray(sorted(random.sample(range(nvariant), k=tmp_nvariant)), np.uint32)
    got_genotypes_2d = np.empty([tmp_nvariant, cur_nsample], np.int8)
    got_acodes_2d = np.empty([tmp_nvariant, 2 * cur_nsample], np.int32)
    got_genotypes_t = np.empty([cur_nsample, tmp_nvariant], np.int8)

    r.read_range(vidx_start, vidx_end, got_genotypes_2d)
    assert np.array_equal(got_genotypes_2d, want_genotypes[vidx_start:vidx_end])
    r.read_range(vidx_start, vidx_end, got_genotypes_t, sample_maj=True)
    assert np.array_equal(got_genotypes_2d, np.transpose(got_genotypes_t))

    r.read_list(vidx_list, got_genotypes_2d)
    for i in range(tmp_nvariant):
        assert np.array_equal(got_genotypes_2d[i], want_genotypes[vidx_list[i]])
    r.read_list(vidx_list, got_genotypes_t, sample_maj=True)
    assert np.array_equal(got_genotypes_2d, np.transpose(got_genotypes_t))

    # fewer variants since we're not testing transpose, and this is relatively
    # slow
    if nvariant > 10:
        tmp_nvariant = random.randrange(5, 10)
    else:
        tmp_nvariant = random.randrange(1, nvariant + 1)
    vidx_start = 0
    if nvariant > tmp_nvariant:
        vidx_start = random.randrange(nvariant - tmp_nvariant)
    vidx_end = vidx_start + tmp_nvariant
    vidx_list = np.asarray(sorted(random.sample(range(nvariant), k=tmp_nvariant)), np.uint32)
    got_acodes_2d = np.empty([tmp_nvariant, 2 * cur_nsample], np.int32)
    r.read_alleles_range(vidx_start, vidx_end, got_acodes_2d)
    for i in range(tmp_nvariant):
        for j in range(cur_nsample):
            assert_alleles(want_genotypes[vidx_start+i][j], got_acodes_2d[i][2*j], got_acodes_2d[i][2*j+1])
    r.read_alleles_list(vidx_list, got_acodes_2d)
    for i in range(tmp_nvariant):
        for j in range(cur_nsample):
            assert_alleles(want_genotypes[vidx_list[i]][j], got_acodes_2d[i][2*j], got_acodes_2d[i][2*j+1])

    got_counts = np.empty([4], np.uint32)
    want_counts = np.empty([4], np.uint32)
    for i in range(tmp_nvariant):
        vidx = vidx_list[i]
        r.count(vidx, got_counts)
        want_counts.fill(0)
        for j in range(cur_nsample):
            want_geno = want_genotypes[vidx][j]
            if want_geno == -9:
                want_counts[3] += 1
            else:
                want_counts[want_geno] += 1
        assert np.array_equal(got_counts, want_counts)
        r.count(vidx, got_counts, allele_idx=0)
        assert got_counts[0] == want_counts[2]
        assert got_counts[1] == want_counts[1]
        assert got_counts[2] == want_counts[0]
        assert got_counts[3] == want_counts[3]


def unphased_biallelic_case(tmp_path, case_idx, nsample_min, nsample_limit, nvariant_min, nvariant_limit):
    # 1. Generate a matrix of genotypes, where ~half have alt-freq < 0.05, at
    #    least one has alt-freq = 1, and at least one is all-missing.
    # 2. Use a mix of append_biallelic() and append_biallelic_batch() to write
    #    these genotypes to a .pgen.
    # 3. Verify that get_raw_sample_ct(), get_variant_ct(), read(),
    #    read_alleles(), read_range(), read_list(), read_alleles_range(),
    #    read_alleles_list(), count() return expected results.  Make sure
    #    sample_maj=True cases are covered.
    # 4. Call change_sample_subset(), and repeat step 3.
    random.seed(case_idx)
    nsample = random.randrange(nsample_min, nsample_limit)
    nvariant = random.randrange(nvariant_min, nvariant_limit)
    test_genotypes = generate_unphased_biallelic_test_genotypes(nsample, nvariant)
    test_pgen_path = bytes(tmp_path / ("unphased_biallelic_" + str(case_idx) + ".pgen"))
    with pgenlib.PgenWriter(test_pgen_path, nsample, variant_ct=nvariant, nonref_flags=False) as w:
        for vidx in range(nvariant // 3):
            w.append_biallelic(test_genotypes[vidx])
        w.append_biallelic_batch(test_genotypes[nvariant // 3 : (2 * nvariant) // 3])
        for vidx in range((2 * nvariant) // 3, nvariant):
            w.append_biallelic(test_genotypes[vidx])
    with pgenlib.PgenReader(test_pgen_path) as r:
        check_unphased_biallelic_read_concordance(r, nsample, nvariant, test_genotypes, None)
        sample_subset = sorted(random.sample(range(nsample), k=(nsample+1) // 2))
        r.change_sample_subset(np.asarray(sample_subset, np.uint32))
        check_unphased_biallelic_read_concordance(r, nsample, nvariant, test_genotypes, sample_subset)


def test_unphased_biallelic(tmp_path):
    ncase = 5
    # We want some cases to have dimensions > 256, so we can catch more
    # transpose bugs.
    for case_idx in range(0, ncase):
        unphased_biallelic_case(tmp_path, case_idx, 260, 340, 260, 340)
    # Also cover smaller possibilities.
    for case_idx in range(ncase, 2*ncase):
        unphased_biallelic_case(tmp_path, case_idx, 1, 100, 260, 340)
    for case_idx in range(2*ncase, 3*ncase):
        unphased_biallelic_case(tmp_path, case_idx, 260, 340, 1, 100)
    for case_idx in range(3*ncase, 4*ncase):
        unphased_biallelic_case(tmp_path, case_idx, 1, 100, 1, 100)


def generate_phased_multiallelic_test_acodes(nsample, nvariant, allele_ct_limit):
    allele_codes = np.zeros([nvariant, 2*nsample], dtype=np.int32)
    phasepresent_bools = np.zeros([nvariant, nsample], dtype=np.bool_)
    allele_idx_offsets = np.zeros([nvariant+1], dtype=np.uintp)
    phasepresent_bools[(nvariant // 3):nvariant].fill(True)
    for vidx in range(nvariant):
        approx_freq = 0.0
        if random.randrange(2) == 0:
            approx_freq = random.random() * 0.05
        else:
            approx_freq = random.random()
        attempts = int(2 * approx_freq * nvariant)
        for i in range(attempts):
            allele_codes[vidx][random.randrange(2*nsample)] = random.randrange(1, allele_ct_limit)

        # Throw in some missing genotypes.
        while True:
            if random.randrange(2) == 0:
                break
            sample_idx = random.randrange(nsample)
            allele_codes[vidx][2*sample_idx] = -9
            allele_codes[vidx][2*sample_idx+1] = -9
            # in case it's in the all-phased range
            phasepresent_bools[vidx][sample_idx] = False

    if nvariant >= 2:
        all_missing_vidx = random.randrange(nvariant)
        allele_codes[all_missing_vidx].fill(-9)
        phasepresent_bools[all_missing_vidx].fill(False)

    # Now adjust for phase.
    # First third are all-unphased, second third are all-phased, last third is
    # random.
    for vidx in range(nvariant // 3):
        for i in range(nsample):
            ac0 = allele_codes[vidx][2*i]
            ac1 = allele_codes[vidx][2*i+1]
            if (ac0 == ac1):
                if ac0 != -9:
                    # Even in the all-unphased case,
                    # read_alleles_and_phasepresent() will mark homozygous
                    # genotypes as phased.
                    phasepresent_bools[vidx][i] = True
            elif ac0 > ac1:
                allele_codes[vidx][2*i], allele_codes[vidx][2*i+1] = ac1, ac0
    for vidx in range((2 * nvariant) // 3, nvariant):
        attempts = nsample // 2
        for i in range(attempts):
            sample_idx = random.randrange(nsample)
            ac0 = allele_codes[vidx][2*sample_idx]
            ac1 = allele_codes[vidx][2*sample_idx+1]
            if ac0 != ac1:
                phasepresent_bools[vidx][sample_idx] = False
                if ac0 > ac1:
                    allele_codes[vidx][2*sample_idx] = ac1
                    allele_codes[vidx][2*sample_idx+1] = ac0
    offset = 0
    for vidx in range(nvariant):
        max_allele_code_p1 = 1 + np.amax(allele_codes[vidx], initial=1)
        if max_allele_code_p1 < allele_ct_limit:
            if random.randrange(10) == 0:
                max_allele_code_p1 += 1
        offset += max_allele_code_p1
        allele_idx_offsets[vidx+1] = offset

    return allele_codes, phasepresent_bools, allele_idx_offsets


def make_allele_cts(allele_idx_offsets):
    nvariant = len(allele_idx_offsets) - 1
    allele_cts = np.empty([nvariant], np.uint32)
    for i in range(nvariant):
        allele_cts[i] = allele_idx_offsets[i+1] - allele_idx_offsets[i]
    return allele_cts


def assert_geno(a0, a1, got_geno, aidx):
    if got_geno == -9:
        assert (a0 == -9) and (a1 == -9)
    elif got_geno == 0:
        assert (a0 != aidx) and (a1 != aidx)
    elif got_geno == 1:
        assert (a0 == aidx) != (a1 == aidx)
    else:
        assert (got_geno == 2)
        assert (a0 == aidx) and (a1 == aidx)


def expected_phased_dosages(acodes, phasepresent, aidx):
    # acodes: [..., 2 * nsample] allele codes; phasepresent: [..., nsample]
    # Phased: per-haplotype indicator.  Unphased het carrying aidx once:
    # 0.5 on each haplotype.  Missing: -9.
    hap0 = acodes[..., 0::2]
    hap1 = acodes[..., 1::2]
    want = np.empty(acodes.shape, np.float64)
    want[..., 0::2] = (hap0 == aidx)
    want[..., 1::2] = (hap1 == aidx)
    split = ((hap0 == aidx) != (hap1 == aidx)) & np.logical_not(phasepresent)
    want[..., 0::2][split] = 0.5
    want[..., 1::2][split] = 0.5
    missing = (hap0 == -9)
    want[..., 0::2][missing] = -9
    want[..., 1::2][missing] = -9
    return want


def check_phased_multiallelic_read_concordance(r, raw_nsample, nvariant, test_acodes, test_phasepresent_bools, allele_idx_offsets, sample_subset):
    want_acodes = test_acodes
    want_phasepresent = test_phasepresent_bools
    cur_nsample = raw_nsample
    if sample_subset is not None:
        cur_nsample = len(sample_subset)
        want_acodes = np.empty([nvariant, 2*cur_nsample], dtype=np.int32)
        want_phasepresent = np.empty([nvariant, cur_nsample], dtype=np.bool_)
        for vidx in range(nvariant):
            for i in range(cur_nsample):
                src_i = sample_subset[i]
                want_acodes[vidx][2*i] = test_acodes[vidx][2*src_i]
                want_acodes[vidx][2*i+1] = test_acodes[vidx][2*src_i+1]
                want_phasepresent[vidx][i] = test_phasepresent_bools[vidx][src_i]
    assert raw_nsample == r.get_raw_sample_ct()
    assert nvariant == r.get_variant_ct()
    if r.hardcall_phase_present() == False:
        # assert that there are no heterozygous genotypes with phasepresent
        for vidx in range(nvariant):
            for i in range(cur_nsample):
                if want_acodes[vidx][2*i] != want_acodes[vidx][2*i+1]:
                    assert want_phasepresent[vidx][i] == False

    got_genotypes = np.empty([cur_nsample], np.int8)
    got_acodes = np.empty([2 * cur_nsample], np.int32)
    got_phasepresent = np.empty([cur_nsample], np.bool_)
    vidx = random.randrange(nvariant)
    aidx = random.randrange(allele_idx_offsets[vidx+1] - allele_idx_offsets[vidx])
    r.read(vidx, got_genotypes, aidx)
    for i in range(cur_nsample):
        assert_geno(want_acodes[vidx][2*i], want_acodes[vidx][2*i+1], got_genotypes[i], aidx)
    r.read_alleles_and_phasepresent(vidx, got_acodes, got_phasepresent)
    assert np.array_equal(got_acodes, want_acodes[vidx])
    assert np.array_equal(got_phasepresent, want_phasepresent[vidx])
    r.read_alleles(vidx, got_acodes)
    assert np.array_equal(got_acodes, want_acodes[vidx])

    tmp_nvariant = random.randrange(1, nvariant + 1)
    vidx_start = 0
    if nvariant > tmp_nvariant:
        vidx_start = random.randrange(nvariant - tmp_nvariant)
    vidx_end = vidx_start + tmp_nvariant
    vidx_list = np.asarray(sorted(random.sample(range(nvariant), k=tmp_nvariant)), np.uint32)
    got_acodes_2d = np.empty([tmp_nvariant, 2 * cur_nsample], np.int32)
    got_phasepresent_2d = np.empty([tmp_nvariant, cur_nsample], np.bool_)

    r.read_alleles_range(vidx_start, vidx_end, got_acodes_2d)
    assert np.array_equal(got_acodes_2d, want_acodes[vidx_start:vidx_end])
    r.read_alleles_and_phasepresent_range(vidx_start, vidx_end, got_acodes_2d, got_phasepresent_2d)
    assert np.array_equal(got_acodes_2d, want_acodes[vidx_start:vidx_end])
    assert np.array_equal(got_phasepresent_2d, want_phasepresent[vidx_start:vidx_end])
    r.read_alleles_and_phasepresent_list(vidx_list, got_acodes_2d, got_phasepresent_2d)
    for i in range(tmp_nvariant):
        assert np.array_equal(got_acodes_2d[i], want_acodes[vidx_list[i]])
        assert np.array_equal(got_phasepresent_2d[i], want_phasepresent[vidx_list[i]])
    r.read_alleles_list(vidx_list, got_acodes_2d)
    for i in range(tmp_nvariant):
        assert np.array_equal(got_acodes_2d[i], want_acodes[vidx_list[i]])

    # No dosages in this file, so read_phased_dosages*() is derived from
    # hardcalls.
    for dtype in [np.float32, np.float64]:
        vidx = random.randrange(nvariant)
        aidx = random.randrange(allele_idx_offsets[vidx+1] - allele_idx_offsets[vidx])
        got_hap_dosages = np.empty([2 * cur_nsample], dtype)
        r.read_phased_dosages(vidx, got_hap_dosages, allele_idx=aidx)
        assert np.array_equal(got_hap_dosages, expected_phased_dosages(want_acodes[vidx], want_phasepresent[vidx], aidx))
        # allele_idx 0 is valid for every variant
        got_hap_dosages_2d = np.empty([tmp_nvariant, 2 * cur_nsample], dtype)
        r.read_phased_dosages_range(vidx_start, vidx_end, got_hap_dosages_2d, allele_idx=0)
        assert np.array_equal(got_hap_dosages_2d, expected_phased_dosages(want_acodes[vidx_start:vidx_end], want_phasepresent[vidx_start:vidx_end], 0))
        r.read_phased_dosages_list(vidx_list, got_hap_dosages_2d)
        for i in range(tmp_nvariant):
            assert np.array_equal(got_hap_dosages_2d[i], expected_phased_dosages(want_acodes[vidx_list[i]], want_phasepresent[vidx_list[i]], 1))

    vidx = random.randrange(nvariant)
    allele_ct = allele_idx_offsets[vidx + 1] - allele_idx_offsets[vidx]
    type_ct = int((allele_ct * (allele_ct + 1)) // 2)
    want_counts = np.zeros([type_ct + 1], dtype=np.uint32)
    for i in range(cur_nsample):
        a0 = want_acodes[vidx][2*i]
        a1 = want_acodes[vidx][2*i+1]
        if a0 == -9:
            want_counts[type_ct] += 1
        elif a0 <= a1:
            want_counts[a0 + ((a1 * (a1 + 1)) // 2)] += 1
        else:
            want_counts[a1 + ((a0 * (a0 + 1)) // 2)] += 1
    got_counts = np.empty([type_ct + 1], np.uint32)
    r.count(vidx, got_counts, allele_idx=None)
    assert np.array_equal(got_counts, want_counts)


def phased_multiallelic_case(tmp_path, case_idx, nsample_min, nsample_limit, nvariant_min, nvariant_limit, allele_ct_max):
    # 1. Generate allele_codes and phasepresent_bools, with some all-unphased
    #    and some all-phased variants.
    # 2. Use a mix of append_alleles(), append_partially_phased(),
    #    append_alleles_batch(), and append_partially_phased_batch() to write
    #    these genotypes to a .pgen.
    # 3. Write companion .pvar.
    # 4. Verify that
    #      get_raw_sample_ct(),
    #      get_variant_ct()
    #      hardcall_phase_present()
    #      read()
    #      read_alleles[_and_phasepresent]()
    #      read_alleles[_and_phasepresent]_range()
    #      read_alleles[_and_phasepresent]_list()
    #      count()
    #    return expected results.
    # 5. Call change_sample_subset(), and repeat step 4.
    random.seed(case_idx)
    nsample = random.randrange(nsample_min, nsample_limit)
    nvariant = random.randrange(nvariant_min, nvariant_limit)
    allele_ct_limit = random.randrange(2, allele_ct_max + 1)
    test_acodes, test_phasepresent_bools, test_allele_idx_offsets = generate_phased_multiallelic_test_acodes(nsample, nvariant, allele_ct_limit)
    test_pgen_path = bytes(tmp_path / ("phased_multiallelic_" + str(case_idx) + ".pgen"))
    with pgenlib.PgenWriter(test_pgen_path, nsample, variant_ct=nvariant, nonref_flags=False, allele_ct_limit=allele_ct_limit, hardcall_phase_present=True) as w:
        for vidx in range(nvariant // 6):
            w.append_alleles(test_acodes[vidx], allele_ct = test_allele_idx_offsets[vidx+1] - test_allele_idx_offsets[vidx])
        w.append_alleles_batch(test_acodes[nvariant // 6 : nvariant // 3], allele_cts = make_allele_cts(test_allele_idx_offsets[nvariant // 6 : (nvariant // 3) + 1]))
        for vidx in range(nvariant // 3, nvariant // 2):
            w.append_alleles(test_acodes[vidx], all_phased=True, allele_ct = test_allele_idx_offsets[vidx+1] - test_allele_idx_offsets[vidx])
        w.append_alleles_batch(test_acodes[nvariant // 2 : (2 * nvariant) // 3], all_phased=True, allele_cts = make_allele_cts(test_allele_idx_offsets[nvariant // 2 : ((2 * nvariant) // 3) + 1]))
        for vidx in range((2 * nvariant) // 3, (5 * nvariant) // 6):
            w.append_partially_phased(test_acodes[vidx], test_phasepresent_bools[vidx], allele_ct = test_allele_idx_offsets[vidx+1] - test_allele_idx_offsets[vidx])
        w.append_partially_phased_batch(test_acodes[(5 * nvariant) // 6 : nvariant], test_phasepresent_bools[(5 * nvariant) // 6 : nvariant], allele_cts = make_allele_cts(test_allele_idx_offsets[(5 * nvariant) // 6 : nvariant + 1]))
    test_pvar_path = bytes(tmp_path / ("phased_multiallelic_" + str(case_idx) + ".pvar"))
    with open(test_pvar_path, 'w', newline='') as pvarfile:
        w = csv.writer(pvarfile, delimiter='\t')
        w.writerow(['#CHROM', 'POS', 'ID', 'REF', 'ALT'])
        for vidx in range(nvariant):
            altstr = ",".join(['A'+str(aidx) for aidx in range(1, test_allele_idx_offsets[vidx+1] - test_allele_idx_offsets[vidx])])
            w.writerow(['chr1', str(vidx + 1), 'var' + str(vidx + 1), 'A0', altstr])
    with pgenlib.PvarReader(test_pvar_path) as pvar:
        with pgenlib.PgenReader(test_pgen_path, pvar=pvar) as r:
            check_phased_multiallelic_read_concordance(r, nsample, nvariant, test_acodes, test_phasepresent_bools, test_allele_idx_offsets, None)
            sample_subset = sorted(random.sample(range(nsample), k=(nsample+1) // 2))
            r.change_sample_subset(np.asarray(sample_subset, np.uint32))
            check_phased_multiallelic_read_concordance(r, nsample, nvariant, test_acodes, test_phasepresent_bools, test_allele_idx_offsets, sample_subset)


CORRUPT_LD_PGEN_B64 = (
    "bBsQHgAAAAEBAABFbgAAAAAA/wAZCRwJHAkZCRkMGQkcDBwJGQkZCRkJGQkZCRsJGQw3ACoA"
    "KgAwAC0AKwA2ADAANgAoADEAMAAwACYALgAwADAAKwAyACsAOgArADcAKwA4ACsAMwAwADcA"
    "JQABlAAAAAAACEBBQAAAgAFsCCAAIEAEQgAAAAAACAoIAgQAAq8ACjoA9432Ago4AAII0UwD"
    "DdMFAQIAAAAAEARFiIEAAAAACKAAQAAhREACAYgAAQAAA4AAAADwt1XKBV3+FQcAVZVVVVUB"
    "GAULFwgPCg0JBREGBAMUBwMe/wcAHzUNSg0BCdGfEEkAAQAC6JABQAAAihAEAABCEgAAAAEA"
    "QAghIAAABBCIAAEAAAHKAAIAW/5LF+sKBAEFGAIAlVVVVVVVBQsGCQILAwwIEQkFEw8BIA8H"
    "EAEJBQMAXm52mmwBBTmtIw0GAQAAUCAJQAEAiAIAoAEAAIAQAEAAACAAGBAiFEABAAAIAADw"
    "7//6A4yCZgEAAgAAADgAIBBAAAICAACIhCQAEgAADAAAQQCAIABAJAABrAACABvLtwP/lwAB"
    "BZ3AYgZ0AQEQAGURAYAAABQEAEAFgBACEAEEAABAABAAGgAIBAASAAABOAACAPZ3Px/pujoB"
    "BAGKAAADAEAAUAAEAAAAAAAEYAIAAQQYCwBAgAAAABAMRQABGgACAL+y/AqEnAUBCD/QygZy"
    "ExgCAFVVlVVVVQ4BEBQEBAUDBysBARwFBggTEAEUEQsDADlbfmFNAQQBAAJoADAIoAAAACSg"
    "GBCAAAQAAAAhAQgQBAAAMUAAgAIAAPAZ/lc1RGMEMUa2eIs1AQAKFgAGAAABAAAEXAAACABg"
    "CCACAAABAAgAAAAQRAUhAAEBAAIAZe/HBEpHAAEIGAQAZVVVaVVVBg4OBg0RAQEJBwoEAxEX"
    "ERwDBRsCBwkA+V8fU+IBB0QJjcKzAVIJFhUAVZVVVVUJExAqAxcHBwcKCgMEBwoGBwwBBRgI"
    "ALy/B5lxA0QYGQBVVVVVVZUHEhQJAQICBAcCDgICEwwTBRgPBAwKCQByWTtCGQEEC91lALAD"
    "AQCABAoAAAEQABAAAgAAhEAAAAAEAiAxQCBIAAIAgAwgAQHYAAIA+R7HBVI7AAEEAQCEAVBA"
    "QSwBAACFAAAACAAgAQAAGAAAAQEAgwQAAACIAADwU8ybC3IYqXFiHbYBAQICAAAAQAQEAQgQ"
    "AgCCEIYgACIJAgAiAgEQCAgAAAIAAADwnn6+Hyw2LwEAEAgICAACKAABAAAAISABDCAKQaAQ"
    "ECQQAgAAQIAIAgEA8BJue73I4gSz80ApAOcVAQgMAAABAACAAEEEAgAADCAAAkEQBICpAAgA"
    "IOACAgIAAADw389yN/2/NwEAEAgoIAgAAGCAAACEIwCAaIgQAAQUCwACgAAAAAAgQQEBTQAC"
    "AHv7568AQa55AQEJs94mwAY64gEBAEgAAQQAAJiACAAAAEIAEAAigACABAgwIJACkAKIAAkA"
    "APCcTr86NssDAQBIHCEAhAAIAAAABKAACBCAAACAAEQBQABAUAAAKEABAAI1AAqQAQCORuMC"
    "3RwBCJ2ZgThYBgEFMABIAACAAEBiIAAACAEEAEAIAAAKAMEgAAEBBCCAgAAA8J1DfwPJWgEB"
    "AAQRAAAGBFACAAFIUCAACQAECYAAAAgYAhAgAIEAMIAAAWMAAgBajvkrVdsCAQT3tKngAtP1"
    "AQFAVAAJAACgAAAAEACAABAAIEAEAAAgEQAgQGBAAAAQhAAA8IvL/wDUsgABAAAAIAAAIEAV"
    "QMIDkQBQCQEAAQCgAQUAACAAAIEASAAAAPD6APo+TIV2AO07bVQyWwIBMAIeAAhAgAACgAAA"
    "ARQAAAgggAhAAgAAgAEAACmBQEAAAToAAgD2v60vGKJWAQgBAAhAgAAQBBAIShATAAEABYlE"
    "AAAAgQEAiABAAEACAAEAAegAAgDe0fN/wmx0AQr53Nch8qUAFxMAVVVlVVUVIgIOAgEFCQwH"
    "EgQFAQEIDw0YFgIDHPCo3zlLJQ=="
)


def test_read_after_error_on_corrupt_pgen(tmp_path):
    # A failed read must not leave a stale LD base for later reads to trust.
    path = tmp_path / "corrupt.pgen"
    path.write_bytes(base64.b64decode(CORRUPT_LD_PGEN_B64))
    offsets = np.arange(31, dtype=np.uintp) * 4
    try:
        r = pgenlib.PgenReader(bytes(path), allele_idx_offsets=offsets)
    except RuntimeError:
        pytest.skip("this platform rejects the corrupt file when opening it")
    buf = np.empty([r.get_raw_sample_ct()], np.int8)
    for variant_idx in range(30):
        for allele_idx in (1, 2):
            try:
                r.read(variant_idx, buf, allele_idx)
            except RuntimeError:
                pass
    r.close()


def test_phased_multiallelic(tmp_path):
    ncase = 500
    for case_idx in range(0, ncase):
        phased_multiallelic_case(tmp_path, case_idx, 1, 100, 1, 100, 2)
    for case_idx in range(ncase, 2*ncase):
        phased_multiallelic_case(tmp_path, case_idx, 1, 100, 1, 100, 255)

def check_bim_concordance(bimr, chrom_list, pos_list, id_list, ref_list, alt_list):
    nvariant = bimr.get_variant_ct()
    assert nvariant == len(chrom_list)

    assert bimr.get_max_allele_ct() == 2

    ncheck = 5
    for _ in range(0, ncheck):
        vidx = random.randrange(nvariant)
        assert chrom_list[vidx].encode("utf-8") == bimr.get_variant_chrom(vidx)
        assert pos_list[vidx] == bimr.get_variant_pos(vidx)
        assert id_list[vidx].encode("utf-8") == bimr.get_variant_id(vidx)
        assert ref_list[vidx].encode("utf-8") == bimr.get_allele_code(vidx, 0)
        assert alt_list[vidx].encode("utf-8") == bimr.get_allele_code(vidx, 1)

def bim_case(tmp_path, case_idx, nvariant_min, nvariant_limit):
    # A .bim file is supposed to be grandfathered in as a valid .pvar.
    # This was broken in pvar_ffi_support before Jan 2025.
    random.seed(case_idx)
    nvariant = random.randrange(nvariant_min, nvariant_limit)

    chrom_list = [random.choice(['chr1', 'chr21', 'PAR1', 'chrX', 'HLA-DRB1*13:01:01'])
                  for _ in range(nvariant)]
    pos_list = [random.randrange(-2147483646, 2147483647)
                for _ in range(nvariant)]
    id_list = [''.join(random.choices(string.ascii_letters + string.digits,
                                      k=random.randrange(1, 20)))
               for _ in range(nvariant)]
    ref_list = [random.choice(['A', 'C', 'ACT']) for _ in range(nvariant)]
    alt_list = [random.choice(['G', 'T', '<DEL>']) for _ in range(nvariant)]

    test_bim_path = bytes(tmp_path / ("test_" + str(case_idx) + ".bim"))
    with open(test_bim_path, 'w', newline='') as bimfile:
        w = csv.writer(bimfile, delimiter='\t')
        for vidx in range(nvariant):
            # CHROM ID CM POS ALT REF
            w.writerow([chrom_list[vidx], id_list[vidx], str(pos_list[vidx]),
                        alt_list[vidx], ref_list[vidx]])
    with pgenlib.PvarReader(test_bim_path) as bimr:
        check_bim_concordance(bimr, chrom_list, pos_list, id_list, ref_list, alt_list)

def test_sparse_dosages_ref_missing(tmp_path):
    path = bytes(tmp_path / "ref.pgen")
    geno = np.full(1000, 2, np.int8)
    geno[[3, 500]] = 0
    geno[7] = 1
    geno[9] = -9
    with pgenlib.PgenWriter(path, 1000, variant_ct=1, nonref_flags=False) as w:
        w.append_biallelic(geno)
    with pgenlib.PgenReader(path) as r:
        for read_sparse_dosages in (r.read_sparse_dosages32, r.read_sparse_dosages64):
            sample_idxs, dosages = read_sparse_dosages(0, 0)
            assert sample_idxs.tolist() == [3, 7, 9, 500]
            assert dosages.tolist() == [2, 1, -9, 2]


def test_bim(tmp_path):
    ncase = 5
    for case_idx in range(0, ncase):
        bim_case(tmp_path, case_idx, 1, 100)


def test_phased_dosages_from_unphased_dosages(tmp_path):
    # Dosages written by append_dosages() carry no phase, so each haplotype
    # gets half of the read_dosages() value.
    random.seed(0)
    for case_idx in range(20):
        nsample = random.randrange(1, 300)
        nvariant = random.randrange(1, 20)
        rng = np.random.default_rng(case_idx)
        dosages = rng.uniform(0.0, 2.0, size=(nvariant, nsample))
        dosages[rng.random((nvariant, nsample)) < 0.05] = -9
        test_pgen_path = bytes(tmp_path / ("unphased_dosages_" + str(case_idx) + ".pgen"))
        with pgenlib.PgenWriter(test_pgen_path, nsample, variant_ct=nvariant, nonref_flags=False, dosage_present=True) as w:
            w.append_dosages_batch(dosages)
        with pgenlib.PgenReader(test_pgen_path) as r:
            for sample_subset in [None, sorted(random.sample(range(nsample), k=(nsample+1) // 2))]:
                cur_nsample = nsample
                if sample_subset is not None:
                    r.change_sample_subset(np.asarray(sample_subset, np.uint32))
                    cur_nsample = len(sample_subset)
                for aidx in [0, 1]:
                    want_dosages = np.empty([nvariant, cur_nsample], np.float64)
                    r.read_dosages_range(0, nvariant, want_dosages, allele_idx=aidx)
                    want = np.repeat(np.where(want_dosages == -9, -9, want_dosages / 2), 2, axis=1)
                    got = np.empty([nvariant, 2 * cur_nsample], np.float64)
                    r.read_phased_dosages_range(0, nvariant, got, allele_idx=aidx)
                    assert np.array_equal(got, want)
                    vidx = random.randrange(nvariant)
                    got1 = np.empty([2 * cur_nsample], np.float32)
                    r.read_phased_dosages(vidx, got1, allele_idx=aidx)
                    assert np.array_equal(got1, want[vidx].astype(np.float32))


# Generated with
#   plink2 --vcf hds.vcf dosage=HDS --make-pgen
# from the following VCF entries (FORMAT GT:HDS, except rs4 which is GT only):
#   rs1  0|1:0.1,0.9      1|0:0.8,0.3  0|0:0.05,0.02  1|1:0.95,0.85  0|1:0.4,0.45
#   rs2  0|0:0,0          0|1:0,1      1|0:1,0        1|1:1,1        0|1:0.25,0.75
#   rs3  0|1:0.123,0.877  0/1:0.5,0.5  .|.:.,.        0|0:0.2,0.1    1|1:0.6,0.9
#   rs4  0|1              0/1          1|0            .              1/1
#   rs5  0|1:0.1,1        0/1:0.3,0.6  1|0:1,0.2      0/0:0.1,0.1    0|1:0.7,0.2
# HDS_WANT is what plink2 --export vcf vcf-dosage=HDS-force writes back.
HDS_PGEN_B64 = "bBsQBQAAAAUAAABEHgAAAAAAAADQ8PAQ8BgKFAQWxQMDAABAZkZ7BDNzZjbNzAAg7AFmBs38lAEHAhAAQAEA4PUDAwAbAEAAQDMTAGANvs9mBs3s1QILAvUBAwAfZkaaOc1MzQyaORbN7DMzACA="
HDS_WANT = [
    [0.1, 0.9, 0.8, 0.3, 0.05, 0.02, 0.95, 0.85, 0.4, 0.45],
    [0, 0, 0, 1, 1, 0, 1, 1, 0.25, 0.75],
    [0.123, 0.877, 0.5, 0.5, -9, -9, 0.2, 0.1, 0.6, 0.9],
    [0, 1, 0.5, 0.5, 1, 0, -9, -9, 1, 1],
    [0.1, 1, 0.3, 0.6, 1, 0.2, 0.1, 0.1, 0.7, 0.2]]

# Generated with
#   plink2 --vcf ds.vcf dosage=DS --make-pgen
# from these GT:DS entries.  Where no dosage-phase is stored, a phased het
# hardcall determines the split, and an unphased dosage is split evenly.
#   rs1  0|1:1.1   1|0:0.7  0/1:0.7  0|0:0.2
#   rs2  1|0:1.25  0|1:0.9  1/1:1.9  ./.:.
DS_PGEN_B64 = "bBsQAgAAAAQAAABEGAAAAAAAAADw8A4M/QAPZkbNLM0szQwCzSznAAcAUJo5mnkBADA="
DS_WANT = [
    [0.1, 1, 0.7, 0, 0.35, 0.35, 0.1, 0.1],
    [1, 0.25, 0, 0.9, 0.95, 0.95, -9, -9]]


def check_phased_dosage_fixture(tmp_path, name, pgen_b64, want_list):
    test_pgen_path = tmp_path / (name + ".pgen")
    test_pgen_path.write_bytes(base64.b64decode(pgen_b64))
    want = np.asarray(want_list, np.float64)
    nvariant = want.shape[0]
    nsample = want.shape[1] // 2
    missing = (want == -9)
    with pgenlib.PgenReader(bytes(test_pgen_path)) as r:
        for sample_subset in [None, [0, nsample - 1], [1]]:
            if sample_subset is None:
                cols = np.arange(2 * nsample)
            else:
                r.change_sample_subset(np.asarray(sample_subset, np.uint32))
                cols = np.asarray([[2 * s, 2 * s + 1] for s in sample_subset]).ravel()
            for dtype in [np.float32, np.float64]:
                for aidx in [0, 1]:
                    cur_want = want[:, cols]
                    if aidx == 0:
                        cur_want = np.where(missing[:, cols], -9, 1 - cur_want)
                    got = np.empty([nvariant, len(cols)], dtype)
                    r.read_phased_dosages_range(0, nvariant, got, allele_idx=aidx)
                    got_list = np.empty([nvariant, len(cols)], dtype)
                    r.read_phased_dosages_list(np.arange(nvariant, dtype=np.uint32), got_list, allele_idx=aidx)
                    assert np.array_equal(got, got_list)
                    for vidx in range(nvariant):
                        got1 = np.empty([len(cols)], dtype)
                        r.read_phased_dosages(vidx, got1, allele_idx=aidx)
                        assert np.array_equal(got1, got[vidx])
                    assert np.array_equal(got == -9, missing[:, cols])
                    # The sum and difference of the two haplotype dosages are
                    # stored in 1/16384 units.
                    assert np.allclose(got, cur_want, rtol=0, atol=1.0 / 32768 + 1e-6)
                    got_dosages = np.empty([nvariant, len(cols) // 2], dtype)
                    r.read_dosages_range(0, nvariant, got_dosages, allele_idx=aidx)
                    nonmissing = (got_dosages != -9)
                    assert np.allclose((got[:, 0::2] + got[:, 1::2])[nonmissing], got_dosages[nonmissing], rtol=0, atol=1e-6)


def test_count_multiallelic(tmp_path):
    path = bytes(tmp_path / "m.pgen")
    with pgenlib.PgenWriter(path, 4, variant_ct=1, nonref_flags=False, allele_ct_limit=3) as w:
        w.append_alleles(np.array([0, 2, 0, 2, 0, 1, 0, 0], np.int32), allele_ct=3)
    with pgenlib.PgenReader(path, allele_idx_offsets=np.array([0, 3], dtype=np.uintp)) as r:
        got = np.empty([4], np.uint32)
        for allele_idx, want in ((0, [0, 3, 1, 0]), (1, [3, 1, 0, 0]), (2, [2, 2, 0, 0])):
            r.count(0, got, allele_idx)
            assert got.tolist() == want
        with pytest.raises(RuntimeError):
            r.count(0, got, 3)


def test_phased_dosages_hds(tmp_path):
    check_phased_dosage_fixture(tmp_path, "hds", HDS_PGEN_B64, HDS_WANT)
    check_phased_dosage_fixture(tmp_path, "ds", DS_PGEN_B64, DS_WANT)


# Multiallelic dosage fixtures, generated with
#   plink2 --vcf md_hds.vcf dosage=HDS --make-pgen
#   plink2 --vcf md_ds.vcf dosage=DS --make-pgen
# from GT-less VCFs whose per-sample values are MD_HDS_VALS / MD_DS_VALS
# below (FORMAT:HDS lists the first haplotype's ALT dosages, then the
# second's; "." where a sample is missing).  Alleles: m1 A/C,G; b1 A/C;
# m2 A/C,G,T.
MD_HDS_PGEN_B64 = "bBsQAwAAAAUAAABEGgAAAAAAAAD48OgoEDP7Aw8BAAAZM0O4fj5KAwADAQAQuF4fJQcz40gBPgoDAAMBmglI4R8FVQIHAhmaOZo5FH4GAOAU/vsDDwEKFQBgADAAQAUAAQMBAwAgACAAEAAQmhkHzOwAMADABQABAwEDmvlmBgAQABBm5g=="
MD_DS_PGEN_B64 = "bBsQAwAAAAUAAABEGgAAAAAAAABoYGgWCRk7Aw8BABmaeR8FAGADAAMBzWzsAWYm5wMVzQyFe2Ym6wMPAQUNAGDNfJk5BAABBQEAIAAgMxMzEw=="
# One row per haplotype (HDS) or sample (DS), one column per ALT allele;
# -9/NaN = missing.  Biallelic rows are flattened, as append_dosages() and
# append_phased_dosages() also accept for biallelic variants.
MD_HDS_VALS = [
    [[0.1, 0.2], [0.7, 0.05], [1, 0], [0, 1], [-9, -9], [-9, -9], [0.5, 0.5], [0, 0.98], [0.33, 0.33], [0.25, 0.25]],
    [0, 0.9, 1, 0, 0.5, 0.5, 0.2, 0.7, 0.97, 1],
    [[0.1, 0.2, 0.3], [0.4, 0.3, 0.2], [0, 0, 1], [0, 0, 1], [0.25, 0.25, 0.25], [0, 0, 0], [float("nan")] * 3, [float("nan")] * 3, [0, 0, 0], [0.6, 0.4, 0]]]
MD_DS_VALS = [
    [[0.2, 1.7], [1, 1], [-9, -9], [0.05, 0.03], [0.9, 0.6]],
    [0.2, 1, 1.93, -9, 0.6],
    [[0.5, 0.5, 0.5], [0, 2, 0], [1.95, 0, 0], [0.3, 0.3, 0.3], [-9, -9, -9]]]
MD_ALLELE_IDX_OFFSETS = [0, 3, 5, 9]


def md_allele_dosage_cols(vals, allele_ct, row_max):
    # vals rows as above -> (row count, allele_ct) array including REF, with
    # NaN for missing rows.
    vals = np.asarray(vals, np.float64)
    if vals.ndim == 1:
        vals = vals.reshape([-1, 1])
    vals = np.where((vals < 0) | np.isnan(vals), np.nan, vals)
    ref = row_max - vals.sum(axis=1, keepdims=True)
    out = np.concatenate([ref, vals], axis=1)
    assert out.shape[1] == allele_ct
    return out


def write_md_fixture(path, vals_list, is_phased, dtype):
    with pgenlib.PgenWriter(path, 5, variant_ct=len(vals_list), nonref_flags=False, allele_ct_limit=4, dosage_present=True, dosage_phase_present=is_phased) as w:
        for vals in vals_list:
            arr = np.asarray(vals, dtype)
            if is_phased:
                w.append_phased_dosages(arr)
            else:
                w.append_dosages(arr)


def check_md_fixture(tmp_path, name, pgen_b64, vals_list, is_phased):
    fixture_bytes = base64.b64decode(pgen_b64)
    # The writer applies plink2's VCF/BCF import rules.
    for dtype in [np.float32, np.float64]:
        path = tmp_path / (name + "_" + dtype.__name__ + ".pgen")
        write_md_fixture(bytes(path), vals_list, is_phased, dtype)
        assert path.read_bytes() == fixture_bytes
    path = tmp_path / (name + ".pgen")
    path.write_bytes(fixture_bytes)
    allele_idx_offsets = np.asarray(MD_ALLELE_IDX_OFFSETS, np.uintp)
    nsample = 5
    with pgenlib.PgenReader(bytes(path), allele_idx_offsets=allele_idx_offsets) as r:
        for sample_subset in [None, [0, 2, 4], [3]]:
            samples = list(range(nsample)) if sample_subset is None else sample_subset
            if sample_subset is not None:
                r.change_sample_subset(np.asarray(sample_subset, np.uint32))
            hap_cols = np.asarray([[2 * s, 2 * s + 1] for s in samples]).ravel()
            for vidx, vals in enumerate(vals_list):
                allele_ct = MD_ALLELE_IDX_OFFSETS[vidx + 1] - MD_ALLELE_IDX_OFFSETS[vidx]
                if is_phased:
                    want_hap = md_allele_dosage_cols(vals, allele_ct, 1.0)
                else:
                    # unphased dosages are split evenly between haplotypes
                    want_hap = np.repeat(md_allele_dosage_cols(vals, allele_ct, 2.0) / 2, 2, axis=0)
                want_hap = np.where(np.isnan(want_hap), -9, want_hap)[hap_cols]
                for aidx in range(allele_ct):
                    for dtype in [np.float32, np.float64]:
                        got = np.empty([2 * len(samples)], dtype)
                        r.read_phased_dosages(vidx, got, allele_idx=aidx)
                        assert np.array_equal(got == -9, want_hap[:, aidx] == -9)
                        assert np.allclose(got, want_hap[:, aidx], rtol=0, atol=1.0 / 16384)
                        got_range = np.empty([1, 2 * len(samples)], dtype)
                        r.read_phased_dosages_range(vidx, vidx + 1, got_range, allele_idx=aidx)
                        assert np.array_equal(got_range[0], got)
                        got_list = np.empty([1, 2 * len(samples)], dtype)
                        r.read_phased_dosages_list(np.asarray([vidx], np.uint32), got_list, allele_idx=aidx)
                        assert np.array_equal(got_list[0], got)
                    got_dosages = np.empty([len(samples)], np.float64)
                    r.read_dosages(vidx, got_dosages, allele_idx=aidx)
                    nonmissing = (got_dosages != -9)
                    assert np.allclose((got[0::2] + got[1::2])[nonmissing], got_dosages[nonmissing], rtol=0, atol=1e-6)
                with pytest.raises(RuntimeError):
                    r.read_phased_dosages(vidx, got, allele_idx=allele_ct)


def test_multiallelic_dosages(tmp_path):
    check_md_fixture(tmp_path, "md_hds", MD_HDS_PGEN_B64, MD_HDS_VALS, True)
    check_md_fixture(tmp_path, "md_ds", MD_DS_PGEN_B64, MD_DS_VALS, False)


def test_multiallelic_dosage_round_trip(tmp_path):
    rng = np.random.default_rng(0)
    for case_idx in range(12):
        nsample = int(rng.integers(1, 300))
        allele_cts = rng.integers(2, 7, size=int(rng.integers(1, 8)))
        is_phased = (case_idx % 2 == 1)
        row_max = 1.0 if is_phased else 2.0
        row_ct = 2 * nsample if is_phased else nsample
        vals_list = []
        for allele_ct in allele_cts:
            w = rng.random([row_ct, allele_ct])
            w[rng.random([row_ct, allele_ct]) < 0.4] = 0
            w[:, 0] += 1e-3
            vals = (w / w.sum(axis=1, keepdims=True) * row_max)[:, 1:]
            vals[rng.random(row_ct) < 0.05] = -9
            vals_list.append(vals)
        path = bytes(tmp_path / ("md_round_trip_" + str(case_idx) + ".pgen"))
        with pgenlib.PgenWriter(path, nsample, variant_ct=len(allele_cts), nonref_flags=False, allele_ct_limit=int(allele_cts.max()), dosage_present=True, dosage_phase_present=is_phased) as w:
            for vals in vals_list:
                if is_phased:
                    w.append_phased_dosages(vals)
                else:
                    w.append_dosages(vals)
        allele_idx_offsets = np.concatenate([[0], np.cumsum(allele_cts)]).astype(np.uintp)
        with pgenlib.PgenReader(path, allele_idx_offsets=allele_idx_offsets) as r:
            for vidx, vals in enumerate(vals_list):
                allele_ct = allele_cts[vidx]
                want = md_allele_dosage_cols(vals, allele_ct, row_max)
                if is_phased:
                    # a phased missing sample has both haplotypes missing
                    missing = np.repeat(np.isnan(want[0::2, 0]) | np.isnan(want[1::2, 0]), 2)
                else:
                    want = np.repeat(want / 2, 2, axis=0)
                    missing = np.isnan(want[:, 0])
                for aidx in range(allele_ct):
                    got = np.empty([2 * nsample], np.float64)
                    r.read_phased_dosages(vidx, got, allele_idx=aidx)
                    assert np.array_equal(got == -9, missing)
                    assert np.allclose(got[~missing], want[~missing, aidx], rtol=0, atol=1.0 / 8192)


def test_multiallelic_dosage_writer_checks(tmp_path):
    path = bytes(tmp_path / "md_checks.pgen")
    with pgenlib.PgenWriter(path, 2, variant_ct=1, nonref_flags=False, allele_ct_limit=3, dosage_present=True) as w:
        with pytest.raises(RuntimeError):
            # 4 alleles > allele_ct_limit
            w.append_dosages(np.zeros([2, 3], np.float64))
        with pytest.raises(RuntimeError):
            w.append_dosages(np.zeros([1, 2], np.float64))
        with pytest.raises(RuntimeError):
            # dosage_phase_present is False
            w.append_phased_dosages(np.zeros([4, 2], np.float64))
        with pytest.raises(RuntimeError):
            w.append_dosages(np.zeros([2, 2], np.int32))
        w.append_dosages(np.zeros([2, 2], np.float32))


def test_append_sparse(tmp_path):
    # append_sparse() must write exactly what append_biallelic() writes for
    # the equivalent dense genotypes, including when interleaved with dense
    # appends (LD compression against the previous variant), and must accept
    # read_sparse*() output.
    rng = np.random.default_rng(0)
    for case_idx in range(60):
        nsample = int(rng.choice([1, 5, 31, 33, 64, 65, 257, 1000, 4097]))
        nvariant = int(rng.integers(1, 10))
        kwargs = [{}, {"hardcall_phase_present": True}, {"dosage_present": True}][case_idx % 3]
        genos = []
        appends = []
        for vidx in range(nvariant):
            allele_idx = int(rng.integers(0, 2))
            common = 2 - 2 * allele_idx
            geno = np.full(nsample, common, np.int8)
            listed = rng.random(nsample) < rng.choice([0.0, 0.005, 0.05, 0.2, 0.9])
            geno[listed] = rng.choice([0, 1, 2, -9], listed.sum())
            genos.append(geno)
            if rng.random() < 0.2:
                appends.append(None)
                continue
            sample_idxs = np.nonzero(listed)[0]
            # may include the common genotype, which must be dropped
            vals = geno[sample_idxs]
            if allele_idx == 0:
                vals = np.where(vals == -9, -9, 2 - vals)
            dtype = [np.int8, np.int32, np.int64][vidx % 3]
            appends.append((sample_idxs.astype([np.uint32, np.int64][vidx % 2]), vals.astype(dtype), allele_idx))
        dense_path = tmp_path / ("dense_" + str(case_idx) + ".pgen")
        sparse_path = tmp_path / ("sparse_" + str(case_idx) + ".pgen")
        with pgenlib.PgenWriter(bytes(dense_path), nsample, variant_ct=nvariant, nonref_flags=False, **kwargs) as w:
            for geno in genos:
                w.append_biallelic(geno)
        with pgenlib.PgenWriter(bytes(sparse_path), nsample, variant_ct=nvariant, nonref_flags=False, **kwargs) as w:
            for geno, args in zip(genos, appends):
                if args is None:
                    w.append_biallelic(geno)
                else:
                    w.append_sparse(args[0], args[1], allele_idx=args[2])
        assert sparse_path.read_bytes() == dense_path.read_bytes()

    # read_sparse*() round trip
    nsample = 1000
    geno = np.zeros(nsample, np.int8)
    geno[[3, 100, 999]] = [1, 2, -9]
    path = bytes(tmp_path / "sparse_round_trip.pgen")
    with pgenlib.PgenWriter(path, nsample, variant_ct=2, nonref_flags=False) as w:
        w.append_biallelic(geno)
        w.append_biallelic(np.where(geno == -9, -9, 2 - geno).astype(np.int8))
    path2 = bytes(tmp_path / "sparse_round_trip2.pgen")
    with pgenlib.PgenReader(path) as r:
        with pgenlib.PgenWriter(path2, nsample, variant_ct=2, nonref_flags=False) as w:
            w.append_sparse(*r.read_sparse8(0))
            w.append_sparse(*r.read_sparse32(1, allele_idx=0), allele_idx=0)
    assert (tmp_path / "sparse_round_trip2.pgen").read_bytes() == (tmp_path / "sparse_round_trip.pgen").read_bytes()

    w = pgenlib.PgenWriter(bytes(tmp_path / "sparse_errors.pgen"), 10, variant_ct=1, nonref_flags=False)
    for bad_args in [([1, 2], [1]),               # length mismatch
                     ([2, 1], [1, 1]),            # not increasing
                     ([1, 1], [1, 1]),            # duplicate
                     ([10], [1]),                 # out of range
                     ([-1], [1]),
                     ([1], [4]),                  # invalid genotype
                     ([1.0], [1]),                # non-integer
                     ([[1]], [[1]])]:
        with pytest.raises(RuntimeError):
            w.append_sparse(np.asarray(bad_args[0]), np.asarray(bad_args[1]))
    with pytest.raises(RuntimeError):
        w.append_sparse(np.asarray([1]), np.asarray([1]), allele_idx=2)
    w.append_sparse(np.zeros(0, np.uint32), np.zeros(0, np.int8))
    w.close()


def test_append_sparse_dosages(tmp_path):
    # append_sparse_dosages() must write exactly what append_dosages() writes
    # for the equivalent dense dosages, and must accept
    # read_sparse_dosages*() output.
    rng = np.random.default_rng(1)
    for case_idx in range(60):
        nsample = int(rng.choice([1, 5, 31, 33, 64, 65, 257, 1000, 4097]))
        nvariant = int(rng.integers(1, 8))
        dtype = [np.float32, np.float64][case_idx % 2]
        denses = []
        appends = []
        for vidx in range(nvariant):
            allele_idx = int(rng.integers(0, 2))
            listed = rng.random(nsample) < rng.choice([0.0, 0.005, 0.05, 0.3, 1.0])
            ct = int(listed.sum())
            kind = rng.integers(0, 5, ct)
            # integral, near-integral, missing (-9 or NaN), out of range,
            # anything in [0, 2]
            vals = np.select([kind == 0, kind == 1, kind == 2, kind == 3],
                             [rng.integers(0, 3, ct), rng.integers(0, 3, ct) + rng.normal(0, 0.05, ct), rng.choice([-9.0, np.nan], ct), rng.choice([2.00002, -0.00002, 2.5], ct)],
                             rng.random(ct) * 2).astype(dtype)
            sample_idxs = np.nonzero(listed)[0]
            alt_vals = vals if allele_idx == 1 else dtype(2) - vals
            dense = np.full(nsample, 2 - 2 * allele_idx, dtype)
            dense[sample_idxs] = alt_vals
            denses.append(dense)
            if rng.random() < 0.2:
                appends.append(None)
            else:
                appends.append((sample_idxs.astype([np.uint32, np.int64][vidx % 2]), vals, allele_idx))
        dense_path = tmp_path / ("dense_dosages_" + str(case_idx) + ".pgen")
        sparse_path = tmp_path / ("sparse_dosages_" + str(case_idx) + ".pgen")
        with pgenlib.PgenWriter(bytes(dense_path), nsample, variant_ct=nvariant, nonref_flags=False, dosage_present=True) as w:
            for dense in denses:
                w.append_dosages(dense)
        with pgenlib.PgenWriter(bytes(sparse_path), nsample, variant_ct=nvariant, nonref_flags=False, dosage_present=True) as w:
            for dense, args in zip(denses, appends):
                if args is None:
                    w.append_dosages(dense)
                else:
                    w.append_sparse_dosages(args[0], args[1], allele_idx=args[2])
        assert sparse_path.read_bytes() == dense_path.read_bytes()

    # read_sparse_dosages*() round trip
    nsample = 1000
    dosages = np.zeros(nsample, np.float64)
    dosages[[3, 100, 500, 999]] = [0.25, 1, 2, -9]
    path = tmp_path / "sparse_dosages_round_trip.pgen"
    with pgenlib.PgenWriter(bytes(path), nsample, variant_ct=2, nonref_flags=False, dosage_present=True) as w:
        w.append_dosages(dosages)
        w.append_dosages(np.where(dosages == -9, -9, 2 - dosages))
    path2 = tmp_path / "sparse_dosages_round_trip2.pgen"
    with pgenlib.PgenReader(bytes(path)) as r:
        assert r.has_sparse_dosages(0) and r.has_sparse_dosages(1, allele_idx=0)
        with pgenlib.PgenWriter(bytes(path2), nsample, variant_ct=2, nonref_flags=False, dosage_present=True) as w:
            w.append_sparse_dosages(*r.read_sparse_dosages32(0))
            w.append_sparse_dosages(*r.read_sparse_dosages64(1, allele_idx=0), allele_idx=0)
    assert path2.read_bytes() == path.read_bytes()

    w = pgenlib.PgenWriter(bytes(tmp_path / "sparse_dosage_errors.pgen"), 10, variant_ct=1, nonref_flags=False, dosage_present=True)
    for bad_args in [([1, 2], [1.0]),             # length mismatch
                     ([2, 1], [1.0, 1.0]),        # not increasing
                     ([10], [1.0]),               # out of range
                     ([1], [1]),                  # integer dosages
                     ([1.0], [1.0])]:             # non-integer index
        with pytest.raises(RuntimeError):
            w.append_sparse_dosages(np.asarray(bad_args[0]), np.asarray(bad_args[1]))
    with pytest.raises(RuntimeError):
        w.append_sparse_dosages(np.asarray([1]), np.asarray([1.0]), allele_idx=2)
    w.append_sparse_dosages(np.zeros(0, np.uint32), np.zeros(0, np.float32))
    w.close()
    w = pgenlib.PgenWriter(bytes(tmp_path / "sparse_dosage_errors2.pgen"), 10, variant_ct=1, nonref_flags=False)
    with pytest.raises(RuntimeError):
        # dosage_present is False
        w.append_sparse_dosages(np.asarray([1]), np.asarray([0.5]))
    w.append_sparse(np.asarray([1]), np.asarray([1]))
    w.close()


def test_argument_checks(tmp_path):
    path = bytes(tmp_path / "b.pgen")
    geno = np.array([0, 1, 2, 0], np.int8)
    with pgenlib.PgenWriter(path, 4, variant_ct=1, nonref_flags=False) as w:
        w.append_biallelic(geno)
        with pytest.raises(RuntimeError):
            w.append_biallelic(geno)
    r = pgenlib.PgenReader(path)
    got = np.empty([4], np.int8)
    got_dosages = np.empty([4], np.float64)
    with pytest.raises(RuntimeError):
        r.read(0, got, allele_idx=7)
    with pytest.raises(RuntimeError):
        r.read_dosages(0, got_dosages, allele_idx=256)
    readonly = np.empty([4], np.int8)
    readonly.flags.writeable = False
    with pytest.raises(RuntimeError):
        r.read(0, readonly)
    r.read(0, got)
    assert got.tolist() == geno.tolist()
    r.close()
    with pytest.raises(RuntimeError):
        r.read(0, got)
    with pytest.raises(RuntimeError):
        r.change_sample_subset()


def test_phased_dosages_errors(tmp_path):
    test_pgen_path = tmp_path / "hds.pgen"
    test_pgen_path.write_bytes(base64.b64decode(HDS_PGEN_B64))
    with pgenlib.PgenReader(bytes(test_pgen_path)) as r:
        buf = np.empty([10], np.float64)
        with pytest.raises(RuntimeError):
            r.read_phased_dosages(0, np.empty([9], np.float64))
        with pytest.raises(RuntimeError):
            r.read_phased_dosages(0, np.empty([10], np.int32))
        with pytest.raises(RuntimeError):
            r.read_phased_dosages(5, buf)
        with pytest.raises(RuntimeError):
            r.read_phased_dosages(0, buf, allele_idx=2)
        with pytest.raises(RuntimeError):
            r.read_phased_dosages_range(0, 5, np.empty([5, 9], np.float32))
        with pytest.raises(RuntimeError):
            r.read_phased_dosages_list(np.asarray([0, 5], np.uint32), np.empty([2, 10], np.float32))


@pytest.mark.parametrize("allele_ct", [3, 4, 20])
def test_count_multiallelic_random(tmp_path, allele_ct):
    # count(..., allele_idx) on multiallelic variants, against counts computed
    # directly from the allele codes, with and without a sample subset.  This
    # exercises both the sparse and dense ALT1+/ALTx-ALTy patch encodings.
    # Fixed in #666: skipping a sparse REF/ALTx patch list also skipped
    # genotype bytes that aren't there; with 3 alleles, het-counting
    # subtracted matching homozygotes twice; and with more than 16 alleles,
    # byte-wide patch values were matched as if they were nybble pairs.
    random.seed(allele_ct)
    nsample = 300
    nvariant = 40
    codes = np.zeros([nvariant, 2 * nsample], np.int32)
    for vidx in range(nvariant):
        # Vary the fraction of non-REF/ALT1 calls across variants; the
        # smallest fractions produce sparsely-stored (difflist) patches.
        rare_frac = (0.0, 0.002, 0.005, 0.02, 0.125, 0.25, 0.5, 0.75)[vidx % 8]
        for sidx in range(nsample):
            for h in range(2):
                r = random.random()
                if r < 0.02:
                    a = -9
                elif r < rare_frac:
                    a = random.randrange(2, allele_ct)
                else:
                    a = random.randrange(2)
                codes[vidx, 2 * sidx + h] = a
            if (codes[vidx, 2 * sidx] == -9) != (codes[vidx, 2 * sidx + 1] == -9):
                codes[vidx, 2 * sidx: 2 * sidx + 2] = -9
    path = bytes(tmp_path / "m.pgen")
    with pgenlib.PgenWriter(path, nsample, variant_ct=nvariant, nonref_flags=False, allele_ct_limit=allele_ct) as w:
        for vidx in range(nvariant):
            w.append_alleles(codes[vidx], allele_ct=allele_ct)
    offsets = np.arange(nvariant + 1, dtype=np.uintp) * allele_ct
    subset = np.array(sorted(random.sample(range(nsample), nsample // 3)), dtype=np.uint32)
    for sample_subset in (None, subset):
        kwargs = {} if sample_subset is None else {"sample_subset": sample_subset}
        cols = np.arange(nsample) if sample_subset is None else subset.astype(np.int64)
        with pgenlib.PgenReader(path, allele_idx_offsets=offsets, **kwargs) as r:
            got = np.empty([4], np.uint32)
            for vidx in range(nvariant):
                pairs = codes[vidx].reshape(nsample, 2)[cols]
                missing = pairs[:, 0] == -9
                for allele_idx in range(allele_ct):
                    copies = (pairs == allele_idx).sum(axis=1)
                    want = [int(((copies == k) & ~missing).sum()) for k in range(3)] + [int(missing.sum())]
                    r.count(vidx, got, allele_idx)
                    assert got.tolist() == want, (vidx, allele_idx, got.tolist(), want)


@pytest.mark.parametrize("allele_ct", [3, 4, 20])
def test_count_multiallelic_sparse_patch(tmp_path, allele_ct):
    # Only three REF/ALTx hets, so they're stored as a sparse list.  Skipping
    # that list used to also skip genotype bytes that aren't present, after
    # which count() errored out or read the wrong values.
    random.seed(allele_ct)
    nsample = 300
    codes = np.zeros(2 * nsample, np.int32)
    for sidx in range(nsample):
        codes[2 * sidx + 1] = 1 if random.random() < 0.4 else 0
    for sidx, allele in ((10, 2), (70, allele_ct - 1), (150, 2)):
        codes[2 * sidx: 2 * sidx + 2] = (0, allele)
    for sidx in (200, 201, 202):
        codes[2 * sidx: 2 * sidx + 2] = (1, 2)
    path = bytes(tmp_path / "m.pgen")
    with pgenlib.PgenWriter(path, nsample, variant_ct=1, nonref_flags=False, allele_ct_limit=allele_ct) as w:
        w.append_alleles(codes, allele_ct=allele_ct)
    pairs = codes.reshape(nsample, 2)
    with pgenlib.PgenReader(path, allele_idx_offsets=np.array([0, allele_ct], dtype=np.uintp)) as r:
        got = np.empty([4], np.uint32)
        for allele_idx in range(allele_ct):
            copies = (pairs == allele_idx).sum(axis=1)
            want = [int((copies == k).sum()) for k in range(3)] + [0]
            r.count(0, got, allele_idx)
            assert got.tolist() == want, (allele_idx, got.tolist(), want)


@pytest.mark.parametrize("hardcall_phase_present", [False, True])
def test_multiallelic_without_allele_idx_offsets(tmp_path, hardcall_phase_present):
    # Without allele_idx_offsets, all variants are treated as biallelic, with
    # ALT2+ collapsed into ALT1 (same as pgenlibr), unless the file also
    # contains phase/dosage data.  The allele-code readers used to error out
    # on multiallelic variants in this case.
    random.seed(7)
    nsample = 300
    allele_cts = [2, 3, 4, 3]
    codes = []
    for allele_ct in allele_cts:
        c = np.zeros(2 * nsample, np.int32)
        for i in range(2 * nsample):
            if random.random() < 0.3:
                c[i] = random.randrange(1, allele_ct)
        for sidx in random.sample(range(nsample), 4):
            c[2 * sidx: 2 * sidx + 2] = -9
        # Unphased hets are read back with the lower code first.
        pairs = c.reshape(nsample, 2)
        pairs.sort(axis=1)
        codes.append(c)
    # one multiallelic variant with only a few ALT2+ calls, stored sparsely
    sparse = np.zeros(2 * nsample, np.int32)
    sparse[[3, 101, 401]] = [1, 2, 2]
    codes.append(sparse)
    allele_cts.append(3)
    nvariant = len(codes)
    allele_idx_offsets = np.zeros(nvariant + 1, np.uintp)
    allele_idx_offsets[1:] = np.cumsum(allele_cts)
    path = bytes(tmp_path / ("m" + str(int(hardcall_phase_present)) + ".pgen"))
    with pgenlib.PgenWriter(path, nsample, variant_ct=nvariant, nonref_flags=False, allele_ct_limit=4, hardcall_phase_present=hardcall_phase_present) as w:
        for allele_ct, c in zip(allele_cts, codes):
            w.append_alleles(c, all_phased=hardcall_phase_present, allele_ct=allele_ct)
    with open(path, "rb") as f:
        header_ctrl = f.read(12)[11]
    assert ((header_ctrl & 15) < 4) == (not hardcall_phase_present)
    if hardcall_phase_present:
        with pytest.raises(RuntimeError, match="phase/dosage info simultaneously present"):
            pgenlib.PgenReader(path)
        return
    collapsed_codes = [np.where(c > 1, 1, c) for c in codes]
    def collapsed_geno(c):
        pairs = c.reshape(nsample, 2)
        g = (pairs > 0).sum(axis=1).astype(np.int32)
        g[(pairs < 0).any(axis=1)] = -9
        return g
    with pgenlib.PgenReader(path) as r:
        geno = np.empty(nsample, np.int32)
        acodes = np.empty(2 * nsample, np.int32)
        phasepresent = np.empty(nsample, np.bool_)
        counts = np.empty(4, np.uint32)
        for vidx in range(nvariant):
            r.read(vidx, geno)
            assert np.array_equal(geno, collapsed_geno(codes[vidx])), vidx
            r.read_alleles(vidx, acodes)
            assert np.array_equal(acodes, collapsed_codes[vidx]), vidx
            r.read_alleles_and_phasepresent(vidx, acodes, phasepresent)
            assert np.array_equal(acodes, collapsed_codes[vidx]), vidx
            r.count(vidx, counts)
            g = collapsed_geno(codes[vidx])
            assert counts.tolist() == [int((g == k).sum()) for k in range(3)] + [int((g < 0).sum())], vidx
            with pytest.raises(RuntimeError):
                r.count(vidx, counts, 2)
        want = np.array(collapsed_codes)
        for hap_maj in (0, 1):
            out = np.empty((2 * nsample, nvariant) if hap_maj else (nvariant, 2 * nsample), np.int32)
            r.read_alleles_range(0, nvariant, out, hap_maj=hap_maj)
            assert np.array_equal(out.T if hap_maj else out, want), hap_maj
            idxs = np.array([4, 1, 2], np.uint32)
            out = np.empty((2 * nsample, 3) if hap_maj else (3, 2 * nsample), np.int32)
            r.read_alleles_list(idxs, out, hap_maj=hap_maj)
            assert np.array_equal(out.T if hap_maj else out, want[idxs]), hap_maj
        out = np.empty((nvariant, 2 * nsample), np.int32)
        pp_out = np.empty((nvariant, nsample), np.bool_)
        r.read_alleles_and_phasepresent_range(0, nvariant, out, pp_out)
        assert np.array_equal(out, want)
        r.read_alleles_and_phasepresent_list(np.array([3, 0], np.uint32), out[:2], pp_out[:2])
        assert np.array_equal(out[:2], want[[3, 0]])
        # sample subset
        subset = np.array(sorted(random.sample(range(nsample), 120)), np.uint32)
        r.change_sample_subset(subset)
        sub_acodes = np.empty(2 * len(subset), np.int32)
        for vidx in range(nvariant):
            r.read_alleles(vidx, sub_acodes)
            assert np.array_equal(sub_acodes, collapsed_codes[vidx].reshape(nsample, 2)[subset].ravel()), vidx
    # With allele_idx_offsets, the real codes are returned.
    with pgenlib.PgenReader(path, allele_idx_offsets=allele_idx_offsets) as r:
        acodes = np.empty(2 * nsample, np.int32)
        for vidx in range(nvariant):
            r.read_alleles(vidx, acodes)
            assert np.array_equal(acodes, codes[vidx]), vidx
