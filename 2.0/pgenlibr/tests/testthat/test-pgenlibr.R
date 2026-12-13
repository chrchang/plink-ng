test_that("writer works", {
  # Round-trip tests for the .pgen writer: write with NewPgenWriter() and the
  # Append*() functions, then read back with the existing reader.
  withr::local_seed(194)
  tmpdir <- withr::local_tempdir()

  write_pvar <- function(path, alt_alleles) {
    n <- length(alt_alleles)
    lines <- c("#CHROM\tPOS\tID\tREF\tALT",
               paste("1", seq_len(n), paste0("v", seq_len(n)), "A", alt_alleles,
                     sep = "\t"))
    writeLines(lines, path)
  }

  # 37 samples: not a multiple of the 32-sample word size.
  sample_ct <- 37L

  # 1. Unphased biallelic hardcalls, from both integer and numeric vectors.
  variant_ct <- 60L
  geno <- matrix(sample(c(0L, 1L, 2L, NA), sample_ct * variant_ct,
                        replace = TRUE, prob = c(0.5, 0.25, 0.2, 0.05)),
                 nrow = sample_ct)
  geno[, 2] <- NA_integer_   # all missing
  geno[, 3] <- 0L            # monomorphic
  geno[, 4] <- 0L            # sparse
  geno[c(5, 20), 4] <- c(1L, 2L)
  geno[, 5] <- 2L            # sparse relative to hom-alt
  geno[7, 5] <- NA_integer_
  pgen_path <- file.path(tmpdir, "hardcalls.pgen")
  pw <- NewPgenWriter(pgen_path, sample_ct, variant_ct, nonref_flags = FALSE)
  for (vidx in seq_len(variant_ct)) {
    if (vidx %% 2 == 0) {
      AppendBiallelic(pw, geno[, vidx])
    } else {
      AppendBiallelic(pw, as.numeric(geno[, vidx]))
    }
  }
  expect_equal(GetWrittenVariantCt(pw), variant_ct)
  expect_error(AppendBiallelic(pw, geno[, 1]))  # too many variants
  ClosePgenWriter(pw)

  pgen <- NewPgen(pgen_path)
  expect_equal(GetRawSampleCt(pgen), sample_ct)
  expect_equal(GetVariantCt(pgen), variant_ct)
  expect_identical(ReadIntList(pgen, seq_len(variant_ct)), geno)
  ibuf <- IntBuf(pgen)
  ReadHardcalls(pgen, ibuf, 4)
  expect_identical(ibuf, geno[, 4])
  ClosePgen(pgen)

  # -9 is accepted as a missing code.
  pgen_path <- file.path(tmpdir, "minus9.pgen")
  pw <- NewPgenWriter(pgen_path, 3L, 1L)
  AppendBiallelic(pw, c(0L, -9L, 2L))
  ClosePgenWriter(pw)
  pgen <- NewPgen(pgen_path)
  expect_identical(ReadIntList(pgen, 1L)[, 1], c(0L, NA, 2L))
  ClosePgen(pgen)

  # 2. Dosages (stored with 1/16384 precision).
  variant_ct <- 20L
  dosages <- matrix(runif(sample_ct * variant_ct, 0, 2), nrow = sample_ct)
  dosages[sample(length(dosages), 30)] <- NA
  dosages[, 2] <- sample(c(0, 1, 2), sample_ct, replace = TRUE)  # integral
  dosages[1:3, 3] <- c(0, 2, NA)
  pgen_path <- file.path(tmpdir, "dosages.pgen")
  pw <- NewPgenWriter(pgen_path, sample_ct, variant_ct, dosage_present = TRUE)
  for (vidx in seq_len(variant_ct)) {
    AppendDosages(pw, dosages[, vidx])
  }
  ClosePgenWriter(pw)

  pgen <- NewPgen(pgen_path)
  buf <- Buf(pgen)
  ibuf <- IntBuf(pgen)
  for (vidx in seq_len(variant_ct)) {
    expected <- dosages[, vidx]
    Read(pgen, buf, vidx)
    expect_identical(is.na(buf), is.na(expected))
    expect_true(all(abs(buf - expected) <= 0.5 / 16384, na.rm = TRUE))
    # Hardcalls are saved when the dosage is within 0.1 of an integer.
    ReadHardcalls(pgen, ibuf, vidx)
    dist <- abs(expected - round(expected))
    near <- !is.na(expected) & (dist < 0.099)
    far <- is.na(expected) | (dist > 0.101)
    expect_identical(ibuf[near], as.integer(round(expected[near])))
    expect_true(all(is.na(ibuf[far])))
  }
  expect_identical(ReadList(pgen, seq_len(variant_ct)) == 0,
                   round(dosages * 16384) == 0)
  ClosePgen(pgen)

  # Hardcalls and dosages can be mixed in one file.
  pgen_path <- file.path(tmpdir, "mixed.pgen")
  pw <- NewPgenWriter(pgen_path, 4L, 2L, dosage_present = TRUE)
  AppendBiallelic(pw, c(0L, 1L, 2L, NA))
  AppendDosages(pw, c(0.25, 1.5, NA, 2))
  ClosePgenWriter(pw)
  pgen <- NewPgen(pgen_path)
  expect_identical(ReadList(pgen, 1:2),
                   matrix(c(0, 1, 2, NA, 0.25, 1.5, NA, 2), nrow = 4))
  ClosePgen(pgen)

  # 3. Phased hardcalls via AppendAlleles().
  variant_ct <- 30L
  pgen_path <- file.path(tmpdir, "phased.pgen")
  pw <- NewPgenWriter(pgen_path, sample_ct, variant_ct,
                      hardcall_phase_present = TRUE)
  acbufs <- list()
  phasepresents <- list()
  for (vidx in seq_len(variant_ct)) {
    acbuf <- matrix(sample(0:1, 2 * sample_ct, replace = TRUE), nrow = 2)
    missing <- sample(sample_ct, 2)
    acbuf[, missing] <- NA_integer_
    phasepresent <- sample(c(TRUE, FALSE), sample_ct, replace = TRUE)
    if (vidx == 1) {
      AppendAlleles(pw, acbuf)
      phasepresent[] <- FALSE
    } else if (vidx == 2) {
      AppendAlleles(pw, acbuf, all_phased = TRUE)
      phasepresent[] <- TRUE
    } else if (vidx == 3) {
      # numeric input, -9 missing code
      acbuf_dbl <- acbuf
      storage.mode(acbuf_dbl) <- "double"
      acbuf_dbl[is.na(acbuf_dbl)] <- -9
      AppendAlleles(pw, acbuf_dbl, phasepresent = phasepresent)
    } else {
      AppendAlleles(pw, acbuf, phasepresent = phasepresent)
    }
    acbufs[[vidx]] <- acbuf
    phasepresents[[vidx]] <- phasepresent
  }
  ClosePgenWriter(pw)

  pgen <- NewPgen(pgen_path)
  expect_true(HardcallPhasePresent(pgen))
  acbuf_out <- IntAlleleCodeBuf(pgen)
  phasepresent_out <- BoolBuf(pgen)
  for (vidx in seq_len(variant_ct)) {
    acbuf <- acbufs[[vidx]]
    ReadAlleles(pgen, acbuf_out, vidx, phasepresent_out)
    het <- !is.na(acbuf[1, ]) & (acbuf[1, ] != acbuf[2, ])
    phased_het <- het & phasepresents[[vidx]]
    expected <- acbuf
    # unphased hets are returned in 0/1 order
    expected[, het & !phased_het] <- c(0L, 1L)
    expect_identical(acbuf_out, expected)
    # homozygous calls always have known phase; the reader reports NA for
    # missing calls
    expected_phasepresent <- !het | phased_het
    expected_phasepresent[is.na(acbuf[1, ])] <- NA
    expect_identical(phasepresent_out, expected_phasepresent)
  }
  ClosePgen(pgen)

  # 4. Multiallelic hardcalls, read back through a hand-written .pvar.
  variant_ct <- 3L
  pgen_path <- file.path(tmpdir, "multiallelic.pgen")
  pvar_path <- file.path(tmpdir, "multiallelic.pvar")
  write_pvar(pvar_path, c("C", "C,G", "C,G,T"))
  acbuf_list <- list(matrix(c(0L, 1L, 1L, 1L, 0L, 0L), nrow = 2),
                     matrix(c(0L, 2L, 1L, 2L, NA, NA), nrow = 2),
                     matrix(c(0L, 0L, 1L, 1L, 0L, 1L), nrow = 2))
  pw <- NewPgenWriter(pgen_path, 3L, variant_ct, allele_ct_limit = 4L)
  AppendAlleles(pw, acbuf_list[[1]])
  AppendAlleles(pw, acbuf_list[[2]])
  # The last ALT allele is unobserved, so allele_ct must be given.
  AppendAlleles(pw, acbuf_list[[3]], allele_ct = 4L)
  ClosePgenWriter(pw)
  pvar <- NewPvar(pvar_path)
  pgen <- NewPgen(pgen_path, pvar = pvar)
  expect_equal(GetAlleleCt(pgen, 2), 3)
  expect_equal(GetAlleleCt(pgen, 3), 4)
  ibuf <- IntBuf(pgen)
  for (vidx in seq_len(variant_ct)) {
    acbuf <- acbuf_list[[vidx]]
    for (allele_num in seq_len(GetAlleleCt(pgen, vidx))) {
      ReadHardcalls(pgen, ibuf, vidx, allele_num)
      expected <- as.integer(colSums(acbuf == allele_num - 1L))
      expect_identical(ibuf, expected)
    }
  }
  ClosePgen(pgen)
  ClosePvar(pvar)

  # 5. Explicit per-variant nonref flags produce a readable file.
  pgen_path <- file.path(tmpdir, "nonref.pgen")
  pw <- NewPgenWriter(pgen_path, 2L, 3L, nonref_flags = c(TRUE, FALSE, TRUE))
  for (vidx in 1:3) {
    AppendBiallelic(pw, c(vidx - 1L, 0L))
  }
  ClosePgenWriter(pw)
  pgen <- NewPgen(pgen_path)
  expect_identical(ReadIntList(pgen, 1:3),
                   matrix(c(0:2, 0L, 0L, 0L), nrow = 2, byrow = TRUE))
  ClosePgen(pgen)

  # 6. Argument checking.
  pgen_path <- file.path(tmpdir, "errors.pgen")
  expect_error(NewPgenWriter(pgen_path, 0L, 1L))
  expect_error(NewPgenWriter(pgen_path, 2L, 0L))
  expect_error(NewPgenWriter(pgen_path, 2L, 3L, nonref_flags = c(TRUE, FALSE)))
  expect_error(NewPgenWriter(file.path(tmpdir, "no_such_dir", "x.pgen"), 2L, 1L))
  pw <- NewPgenWriter(pgen_path, 3L, 2L)
  expect_error(AppendBiallelic(pw, c(0L, 1L)))            # wrong length
  expect_error(AppendBiallelic(pw, c(0L, 1L, 3L)))        # invalid value
  expect_error(AppendBiallelic(pw, c(0, 0.5, 1)))         # invalid value
  expect_error(AppendDosages(pw, c(0, 1, 2)))             # dosage_present FALSE
  expect_error(AppendAlleles(pw, matrix(0L, 2, 3), all_phased = TRUE))
  expect_error(AppendAlleles(pw, matrix(c(0L, NA, 0L, 0L, 0L, 0L), 2)))  # lone NA
  expect_error(AppendAlleles(pw, matrix(c(0L, 2L, 0L, 0L, 0L, 0L), 2)))  # > limit
  AppendBiallelic(pw, c(0L, 1L, 2L))
  expect_error(ClosePgenWriter(pw))                       # too few variants
  expect_equal(GetWrittenVariantCt(pw), 1)
  AppendBiallelic(pw, c(2L, 1L, 0L))
  ClosePgenWriter(pw)
  expect_error(AppendBiallelic(pw, c(0L, 1L, 2L)))        # closed
  ClosePgenWriter(pw)                                     # no-op
  pgen <- NewPgen(pgen_path)
  expect_error(AppendBiallelic(pgen, c(0L, 1L, 2L)))      # not a writer
  expect_identical(ReadIntList(pgen, 1:2), matrix(c(0:2, 2:0), nrow = 3))
  ClosePgen(pgen)

  pw <- NewPgenWriter(file.path(tmpdir, "dosage_errors.pgen"), 2L, 1L,
                      dosage_present = TRUE)
  expect_error(AppendDosages(pw, c(0, 2.5)))
  expect_error(AppendDosages(pw, c(-0.1, 1)))
  AppendDosages(pw, c(NA, 1))
  ClosePgenWriter(pw)
})

test_that("multiallelic variants without a pvar have ALTs collapsed", {
  # Without a pvar (or phase/dosage data), all variants are treated as
  # biallelic, with ALT2+ collapsed into ALT1.  ReadAlleles() used to error
  # out on multiallelic variants in this case.
  tmpdir <- withr::local_tempdir()
  pgen_path <- file.path(tmpdir, "multiallelic_nopvar.pgen")
  acbuf_list <- list(matrix(c(0L, 1L, 1L, 1L, 0L, 0L), nrow = 2),
                     matrix(c(0L, 2L, 1L, 2L, NA, NA), nrow = 2),
                     matrix(c(0L, 3L, 1L, 2L, 0L, 1L), nrow = 2))
  pw <- NewPgenWriter(pgen_path, 3L, 3L, allele_ct_limit = 4L)
  AppendAlleles(pw, acbuf_list[[1]])
  AppendAlleles(pw, acbuf_list[[2]])
  AppendAlleles(pw, acbuf_list[[3]], allele_ct = 4L)
  ClosePgenWriter(pw)
  pgen <- NewPgen(pgen_path)
  ibuf <- IntBuf(pgen)
  acbuf_out <- IntAlleleCodeBuf(pgen)
  acbuf_dbl <- AlleleCodeBuf(pgen)
  phasepresent <- BoolBuf(pgen)
  for (vidx in 1:3) {
    expected <- pmin(acbuf_list[[vidx]], 1L)
    expect_equal(GetAlleleCt(pgen, vidx), 2)
    ReadAlleles(pgen, acbuf_out, vidx)
    expect_identical(acbuf_out, expected)
    ReadAlleles(pgen, acbuf_out, vidx, phasepresent)
    expect_identical(acbuf_out, expected)
    ReadAlleles(pgen, acbuf_dbl, vidx)
    expect_identical(acbuf_dbl, matrix(as.numeric(expected), nrow = 2))
    ReadHardcalls(pgen, ibuf, vidx)
    expect_identical(ibuf, as.integer(colSums(expected)))
  }
  ClosePgen(pgen)
})

test_that("reader rejects an allele the variant does not have", {
  tmpdir <- withr::local_tempdir()
  pgen_path <- file.path(tmpdir, "alleles.pgen")
  pw <- NewPgenWriter(pgen_path, 3L, 1L)
  AppendBiallelic(pw, c(0L, 1L, 2L))
  ClosePgenWriter(pw)
  pgen <- NewPgen(pgen_path)
  expect_error(ReadHardcalls(pgen, IntBuf(pgen), 1L, 3L))
  b <- Buf(pgen)
  expect_error(Read(pgen, b, 1L, 257L))
  Read(pgen, b, 1L, 2L)
  expect_identical(as.numeric(b), c(0, 1, 2))
  ClosePgen(pgen)
})

test_that("VariantScores mean-imputes only fully missing calls", {
  # A dosage far from an integer is stored without a hardcall.  Such calls
  # used to be mean-imputed in addition to contributing their dosage.
  withr::local_seed(667)
  tmpdir <- withr::local_tempdir()
  sample_ct <- 37L
  variant_ct <- 3L
  pgen_path <- file.path(tmpdir, "dosages.pgen")
  pw <- NewPgenWriter(pgen_path, sample_ct, variant_ct, dosage_present = TRUE)
  for (vidx in seq_len(variant_ct)) {
    dosages <- sample(c(0, 1, 2), sample_ct, replace = TRUE)
    dosages[c(3, 8, 20, 33)] <- c(0.5, 1.4, 0.75, 1.6)  # no hardcall
    if (vidx != 2) {
      dosages[c(5, 36)] <- NA                           # fully missing
    }
    AppendDosages(pw, dosages)
  }
  ClosePgenWriter(pw)

  pgen <- NewPgen(pgen_path)
  weights <- rnorm(sample_ct)
  scores <- VariantScores(pgen, weights)
  buf <- Buf(pgen)
  for (vidx in seq_len(variant_ct)) {
    Read(pgen, buf, vidx)
    x <- as.numeric(buf)
    x[is.na(x)] <- mean(x, na.rm = TRUE)
    expect_equal(scores[vidx], sum(weights * x), tolerance = 1e-6)
  }
  ClosePgen(pgen)
})

test_that("ReadList and ReadIntList select an allele", {
  # Multiallelic dosage .pgens generated with
  #   plink2 --vcf md_ds.vcf dosage=DS --make-pgen
  #   plink2 --vcf md_hds.vcf dosage=HDS --make-pgen
  # from GT-less VCFs with 5 samples and these variants and FORMAT values (one
  # ALT dosage per ALT allele for DS; the first haplotype's ALT dosages, then
  # the second's, for HDS; "." = missing):
  #   m1 A/C,G    DS: 0.2,1.7  1,1  .  0.05,0.03  0.9,0.6
  #   b1 A/C      DS: 0.2  1  1.93  .  0.6
  #   m2 A/C,G,T  DS: 0.5,0.5,0.5  0,2,0  1.95,0,0  0.3,0.3,0.3  .
  #   m1 HDS: 0.1,0.2,0.7,0.05  1,0,0,1  .  0.5,0.5,0,0.98  0.33,0.33,0.25,0.25
  #   b1 HDS: 0,0.9  1,0  0.5,0.5  0.2,0.7  0.97,1
  #   m2 HDS: 0.1,0.2,0.3,0.4,0.3,0.2  0,0,1,0,0,1  0.25,0.25,0.25,0,0,0  .
  #           0,0,0,0.6,0.4,0
  hex_to_raw <- function(h) {
    as.raw(strtoi(substring(h, seq(1, nchar(h), 2), seq(2, nchar(h), 2)), 16L))
  }
  ds_hex <- paste0(
    "6c1b100300000005000000441a000000000000006860681609193b030f010019",
    "9a791f05006003000301cd6cec016626e70315cd0c857b6626eb030f01050d00",
    "60cd7c993904000105010020002033133313")
  hds_hex <- paste0(
    "6c1b100300000005000000441a00000000000000f8f0e8281033fb030f010000",
    "193343b87e3e4a030003010010b85e1f250733e348013e0a030003019a0948e1",
    "1f0555020702199a399a39147e0600e014fefb030f010a150060003000400500",
    "0103010300200020001000109a1907ccec003000c00500010301039af9660600",
    "10001066e6")
  # ALT dosages per variant: rows = samples, columns = ALT alleles.
  ds_alt <- list(matrix(c(0.2, 1, NA, 0.05, 0.9, 1.7, 1, NA, 0.03, 0.6), 5),
                 matrix(c(0.2, 1, 1.93, NA, 0.6), 5),
                 matrix(c(0.5, 0, 1.95, 0.3, NA, 0.5, 2, 0, 0.3, NA,
                          0.5, 0, 0, 0.3, NA), 5))
  hds_alt <- list(matrix(c(0.1 + 0.7, 1, NA, 0.5 + 0, 0.33 + 0.25,
                           0.2 + 0.05, 1, NA, 0.5 + 0.98, 0.33 + 0.25), 5),
                  matrix(c(0.9, 1, 1, 0.9, 1.97), 5),
                  matrix(c(0.1 + 0.4, 0, 0.25, NA, 0.6,
                           0.2 + 0.3, 0, 0.25, NA, 0.4,
                           0.3 + 0.2, 2, 0.25, NA, 0), 5))
  # Hardcalls (plink2 --export vcf GT): m1 ./. 1/2 ./. 0/0 ./.;
  # b1 ./. 0/1 1/1 ./. ./.; m2 ./. 2/2 1/1 ./. ./.
  ds_hardcall_alleles <- list(matrix(c(NA, 1L, NA, 0L, NA,
                                       NA, 2L, NA, 0L, NA), 5),
                              matrix(c(NA, 0L, 1L, NA, NA,
                                       NA, 1L, 1L, NA, NA), 5),
                              matrix(c(NA, 2L, 1L, NA, NA,
                                       NA, 2L, 1L, NA, NA), 5))
  tmpdir <- withr::local_tempdir()
  pvar_path <- file.path(tmpdir, "md.pvar")
  writeLines(c("#CHROM\tPOS\tID\tREF\tALT",
               "1\t100\tm1\tA\tC,G",
               "1\t200\tb1\tA\tC",
               "1\t300\tm2\tA\tC,G,T"), pvar_path)
  pvar <- NewPvar(pvar_path)
  for (fixture in list(list("ds", ds_hex, ds_alt), list("hds", hds_hex, hds_alt))) {
    pgen_path <- file.path(tmpdir, paste0(fixture[[1]], ".pgen"))
    writeBin(hex_to_raw(fixture[[2]]), pgen_path)
    alt <- fixture[[3]]
    pgen <- NewPgen(pgen_path, pvar = pvar)
    # NULL allele_num: ALT alleles combined, as before.
    alt_sum <- sapply(alt, rowSums)
    expect_equal(ReadList(pgen, 1:3), alt_sum, tolerance = 1e-4)
    for (allele_num in 1:4) {
      variants <- which(sapply(alt, ncol) + 1 >= allele_num)
      want <- sapply(alt[variants], function(x) {
        cbind(2 - rowSums(x), x)[, allele_num]
      })
      got <- ReadList(pgen, variants, allele_num = allele_num)
      expect_equal(got, unname(want), tolerance = 1e-4)
      got_imputed <- ReadList(pgen, variants, TRUE, allele_num)
      want_imputed <- apply(want, 2, function(x) {
        x[is.na(x)] <- mean(x, na.rm = TRUE)
        x
      })
      expect_equal(got_imputed, unname(want_imputed), tolerance = 1e-4)
      buf <- Buf(pgen)
      ibuf <- IntBuf(pgen)
      got_int <- ReadIntList(pgen, variants, allele_num)
      for (col in seq_along(variants)) {
        Read(pgen, buf, variants[col], allele_num)
        expect_identical(got[, col], as.numeric(buf))
        ReadHardcalls(pgen, ibuf, variants[col], allele_num)
        expect_identical(got_int[, col], as.integer(ibuf))
      }
      if (fixture[[1]] == "ds") {
        want_int <- sapply(ds_hardcall_alleles[variants], function(x) {
          as.integer(rowSums(x == allele_num - 1L))
        })
        expect_identical(got_int, want_int)
      }
      if (length(variants) < 3) {
        expect_error(ReadList(pgen, 1:3, allele_num = allele_num),
                     "allele_num out of range")
        expect_error(ReadIntList(pgen, 1:3, allele_num = allele_num),
                     "allele_num out of range")
      }
    }
    expect_error(ReadList(pgen, 1:3, allele_num = 0L))
    expect_error(ReadList(pgen, 1:3, allele_num = c(1L, 2L)))
    expect_error(ReadIntList(pgen, 1:3, allele_num = NA_integer_))
    ClosePgen(pgen)
  }
  ClosePvar(pvar)
})

test_that("AppendSparseHardcalls and AppendSparse match the dense appends", {
  withr::local_seed(852)
  tmpdir <- withr::local_tempdir()
  read_bytes <- function(path) readBin(path, "raw", file.size(path))
  for (case_idx in 1:40) {
    sample_ct <- sample(c(1L, 5L, 31L, 33L, 64L, 65L, 257L, 1000L, 4097L), 1)
    variant_ct <- sample(1:6, 1)
    dosage_mode <- (case_idx %% 2 == 0)
    dense_path <- file.path(tmpdir, "dense.pgen")
    sparse_path <- file.path(tmpdir, "sparse.pgen")
    pw_dense <- NewPgenWriter(dense_path, sample_ct, variant_ct,
                              dosage_present = dosage_mode)
    pw_sparse <- NewPgenWriter(sparse_path, sample_ct, variant_ct,
                               dosage_present = dosage_mode)
    for (vidx in seq_len(variant_ct)) {
      allele_num <- sample(1:2, 1)
      listed <- which(runif(sample_ct) < sample(c(0, 0.005, 0.05, 0.3, 1), 1))
      if (dosage_mode) {
        vals <- runif(length(listed)) * 2
        kind <- sample(1:4, length(listed), replace = TRUE)
        vals[kind == 1] <- sample(0:2, sum(kind == 1), replace = TRUE)
        vals[kind == 2] <- NA
        vals[kind == 3] <- pmin(pmax(round(vals[kind == 3]) +
                                     rnorm(sum(kind == 3), 0, 0.05), 0), 2)
        dense <- rep(if (allele_num == 2) 0 else 2, sample_ct)
        dense[listed] <- if (allele_num == 2) vals else 2 - vals
        AppendDosages(pw_dense, dense)
        if (runif(1) < 0.2) {
          AppendDosages(pw_sparse, dense)
        } else {
          AppendSparse(pw_sparse, listed, vals, allele_num)
        }
      } else {
        # may include the common genotype, which must be dropped
        counts <- sample(c(0L, 1L, 2L, NA), length(listed), replace = TRUE)
        alt <- if (allele_num == 2) counts else 2L - counts
        dense <- rep(if (allele_num == 2) 0L else 2L, sample_ct)
        dense[listed] <- alt
        AppendBiallelic(pw_dense, dense)
        if (runif(1) < 0.2) {
          AppendBiallelic(pw_sparse, dense)
        } else {
          if (vidx %% 2 == 0) {
            counts <- as.numeric(counts)
            listed <- as.numeric(listed)
          }
          AppendSparseHardcalls(pw_sparse, listed, counts, allele_num)
        }
      }
    }
    ClosePgenWriter(pw_dense)
    ClosePgenWriter(pw_sparse)
    expect_identical(read_bytes(sparse_path), read_bytes(dense_path))
  }

  # ReadSparseHardcalls() / ReadSparse() round trip
  sample_ct <- 1000L
  geno <- rep(0L, sample_ct)
  geno[c(4, 101, 1000)] <- c(1L, 2L, NA)
  dosages <- rep(0, sample_ct)
  dosages[c(4, 101, 501, 1000)] <- c(0.25, 1, 2, NA)
  path <- file.path(tmpdir, "round_trip.pgen")
  pw <- NewPgenWriter(path, sample_ct, 4L, dosage_present = TRUE)
  AppendBiallelic(pw, geno)
  AppendBiallelic(pw, 2L - geno)
  AppendDosages(pw, dosages)
  AppendDosages(pw, 2 - dosages)
  ClosePgenWriter(pw)
  path2 <- file.path(tmpdir, "round_trip2.pgen")
  pgen <- NewPgen(path)
  pw <- NewPgenWriter(path2, sample_ct, 4L, dosage_present = TRUE)
  x <- ReadSparseHardcalls(pgen, 1)
  AppendSparseHardcalls(pw, x$sample_nums, x$counts)
  x <- ReadSparseHardcalls(pgen, 2, allele_num = 1, return_ints = TRUE)
  AppendSparseHardcalls(pw, x$sample_nums, x$counts, allele_num = 1)
  x <- ReadSparse(pgen, 3)
  AppendSparse(pw, x$sample_nums, x$dosages)
  x <- ReadSparse(pgen, 4, allele_num = 1)
  AppendSparse(pw, x$sample_nums, x$dosages, allele_num = 1)
  ClosePgenWriter(pw)
  ClosePgen(pgen)
  expect_identical(read_bytes(path2), read_bytes(path))

  # argument checking
  pw <- NewPgenWriter(file.path(tmpdir, "sparse_errors.pgen"), 10L, 1L)
  expect_error(AppendSparseHardcalls(pw, c(1L, 2L), 1L))         # lengths
  expect_error(AppendSparseHardcalls(pw, c(2L, 1L), c(1L, 1L)))  # order
  expect_error(AppendSparseHardcalls(pw, c(1L, 1L), c(1L, 1L)))  # duplicate
  expect_error(AppendSparseHardcalls(pw, 0L, 1L))                # range
  expect_error(AppendSparseHardcalls(pw, 11L, 1L))
  expect_error(AppendSparseHardcalls(pw, 1.5, 1L))
  expect_error(AppendSparseHardcalls(pw, NA_integer_, 1L))
  expect_error(AppendSparseHardcalls(pw, 1L, 3L))                # value
  expect_error(AppendSparseHardcalls(pw, 1L, 1L, allele_num = 3L))
  expect_error(AppendSparse(pw, 1L, 0.5))                 # dosage_present
  AppendSparseHardcalls(pw, integer(0), integer(0))
  expect_error(AppendSparseHardcalls(pw, 1L, 1L))         # writer full
  ClosePgenWriter(pw)
  pw <- NewPgenWriter(file.path(tmpdir, "sparse_errors2.pgen"), 10L, 1L,
                      dosage_present = TRUE)
  expect_error(AppendSparse(pw, c(1L, 2L), 0.5))
  expect_error(AppendSparse(pw, 1L, 2.5))
  expect_error(AppendSparse(pw, 1L, -9))
  AppendSparse(pw, 3L, NA_real_)
  ClosePgenWriter(pw)
})
