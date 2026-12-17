### parse_pregsf90_qc(): the SNPs preGSf90 dropped (#270) ###

## freqdata.count.after.clean has a row for every SNP: its index and allele
## frequency and, on the row of a SNP that QC dropped only, the reason by name,
## blank-padded to 20 characters ("Call Rate" has a blank in it). So rows have
## 2, 3 or 4 fields. Every line below was written by preGSf90 ver. 1.26
## (Genomic Library 1.323) on simulated data (200 genotyped animals, 200 SNPs),
## and is copied here as written. The reason code is the reason's position in
## preGSf90's own list (OK, Call_Rate, MAF, Monomorphic, Excluded_by_user,
## Mendelian_error, HWE, High_Correlation, Same_Position, LD,
## H2_Gene_Content_Test), whose first seven are codes 1-7 of the preGSf90
## documentation.

## Write lines as a preGSf90 report, with the line endings given: the Windows
## binary ends its lines with CRLF.
write_report <- function(dir, file, lines, eol = '\n')
  writeBin(charToRaw(paste0(lines, eol, collapse = '')), file.path(dir, file))

qc_dir <- function() {
  wd <- tempfile('pregsf90-qc-')
  dir.create(wd)
  wd
}

## Rows 1-30 of the report of a fit with the default genomic list (minfreq
## 0.05, callrate 0.90, verify_parentage 3).
default_after_clean <- c(
    "         1  0.301508                     ",
    "         2  0.615578                     ",
    "         3  0.429648                     ",
    "         4  0.665829                     ",
    "         5  0.341709                     ",
    "         6  0.329146                     ",
    "         7  0.170854                     ",
    "         8  0.422111                     ",
    "         9  0.233668                     ",
    "        10  0.902010                     ",
    "        11  0.655779                     ",
    "        12  0.000000 Call Rate           ",
    "        13  0.758794                     ",
    "        14  0.525126                     ",
    "        15  0.000000 MAF                 ",
    "        16  0.690955                     ",
    "        17  0.663317                     ",
    "        18  0.000000 MAF                 ",
    "        19  0.665829                     ",
    "        20  0.854271                     ",
    "        21  0.500000                     ",
    "        22  0.592965                     ",
    "        23  0.238693                     ",
    "        24  0.000000 Mendelian_error     ",
    "        25  0.711055                     ",
    "        26  0.349246                     ",
    "        27  0.492462                     ",
    "        28  0.505025                     ",
    "        29  0.834171                     ",
    "        30  0.834171                     ")
default_raw <- c(
    "         1  0.301508",
    "         2  0.615000",
    "         3  0.429648",
    "         4  0.665829",
    "         5  0.345000",
    "         6  0.329146",
    "         7  0.170854",
    "         8  0.422111",
    "         9  0.232500",
    "        10  0.902500",
    "        11  0.655000",
    "        12  0.500000",
    "        13  0.755000",
    "        14  0.525000",
    "        15  0.002500",
    "        16  0.690000",
    "        17  0.663317",
    "        18  0.000000",
    "        19  0.665829",
    "        20  0.854271",
    "        21  0.500000",
    "        22  0.595000",
    "        23  0.238693",
    "        24  0.500000",
    "        25  0.711055",
    "        26  0.350000",
    "        27  0.492500",
    "        28  0.505000",
    "        29  0.834171",
    "        30  0.834171")

test_that("the SNPs a default fit dropped are read with their reasons (#270)", {
  for (eol in c('\n', '\r\n')) {
    wd <- qc_dir()
    on.exit(unlink(wd, recursive = TRUE), add = TRUE)
    write_report(wd, 'freqdata.count.after.clean', default_after_clean, eol)
    write_report(wd, 'freqdata.count', default_raw, eol)

    qc <- parse_pregsf90_qc(wd)

    ## rows 12, 15, 18 and 24 of the report; SNP 18 is monomorphic, and
    ## preGSf90 gives MAF as its reason
    expect_identical(qc$excluded_snp$snp, c(12L, 15L, 18L, 24L))
    expect_identical(qc$excluded_snp$exclusion_reason,
                     c('Call Rate', 'MAF', 'MAF', 'Mendelian_error'))
    expect_identical(qc$excluded_snp$exclusion_code, c(1L, 2L, 2L, 5L))

    ## every SNP has its row, in the order of the report
    expect_identical(qc$freq$snp, 1:30)
    expect_identical(qc$freq$frequency[c(1, 11, 13, 30)],
                     c(0.301508, 0.655779, 0.758794, 0.834171))
    expect_identical(qc$freq$exclusion_reason[c(1, 11, 13, 30)],
                     rep('passed', 4))
    expect_identical(qc$freq$exclusion_code[c(1, 11, 13, 30)], rep(0L, 4))

    expect_identical(qc$n_snp_total, 30L)
    expect_identical(qc$n_snp_passed, 26L)
    expect_identical(qc$n_snp_excluded, 4L)
  }
})

test_that("each reason preGSf90 writes is read, with its code (#270)", {

  ## Real rows from fits with: the default list (1-12, 24); minfreq = 0 (18);
  ## extra_options hwe 0.15 and high_correlation 0.025 0.995 (21, 30);
  ## calculate_LD and filter_by_LD 0.8 (29); a map with two SNPs at one
  ## position and check_same_position (40, 41); a map and excludeCHR 2 (191).
  ## preGSf90 writes 0 as the frequency of a dropped SNP, except for
  ## Same_Position and LD; no frequency was used for any of them.
  wd <- qc_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_report(wd, 'freqdata.count.after.clean', c(
    default_after_clean[1:12],
    "        18  0.000000 Monomorphic         ",
    "        21  0.000000 HWE                 ",
    "        24  0.000000 Mendelian_error     ",
    "        29  0.834171 LD                  ",
    "        30  0.000000 High_Correlation    ",
    "        40  0.231156 Same_Position       ",
    "        41  0.675879 Same_Position       ",
    "       191  0.000000 Excluded_by_user    "))

  qc <- parse_pregsf90_qc(wd)

  ex <- qc$excluded_snp
  expect_identical(ex$snp, c(12L, 18L, 21L, 24L, 29L, 30L, 40L, 41L, 191L))
  expect_identical(ex$exclusion_reason,
                   c('Call Rate', 'Monomorphic', 'HWE', 'Mendelian_error', 'LD',
                     'High_Correlation', 'Same_Position', 'Same_Position',
                     'Excluded_by_user'))
  expect_identical(ex$exclusion_code, c(1L, 3L, 6L, 5L, 9L, 7L, 8L, 8L, 4L))
  expect_identical(ex$frequency,
                   rep(NA_real_, 9))

  ## without freqdata.count, the SNPs are counted from this report, which
  ## lists the dropped ones too
  expect_identical(qc$n_snp_total, 20L)
  expect_identical(qc$n_snp_passed, 11L)
  expect_identical(qc$n_snp_excluded, 9L)
})

test_that("a SNP dropped in the first rows of the report is read (#270)", {

  ## SNP 2 is dropped for MAF: the first five rows no longer have two fields
  ## each. Rows 1-5 of the report of a default fit.
  wd <- qc_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_report(wd, 'freqdata.count.after.clean', c(
    "         1  0.303030                     ",
    "         2  0.000000 MAF                 ",
    "         3  0.431818                     ",
    "         4  0.666667                     ",
    "         5  0.343434                     "))
  write_report(wd, 'freqdata.count', c(
    "         1  0.301508",
    "         2  0.002513",
    "         3  0.431818",
    "         4  0.666667",
    "         5  0.345000"))

  qc <- parse_pregsf90_qc(wd)

  expect_identical(qc$excluded_snp$snp, 2L)
  expect_identical(qc$excluded_snp$exclusion_reason, 'MAF')
  expect_identical(qc$freq$snp, 1:5)
  expect_identical(qc$freq$frequency, c(0.30303, NA, 0.431818, 0.666667, 0.343434))
  expect_identical(qc$n_snp_passed, 4L)
  expect_identical(qc$n_snp_excluded, 1L)
})

test_that("a SNP dropped for call rate alone is not read as a SNP of its own (#270)", {

  ## "Call Rate" makes a row of four fields, which read.table() took for two
  ## rows of two: SNP 12, and a SNP "Call" of frequency "Rate". The fit then
  ## completed with 15 rows for 14 SNPs, 15 passed and -1 dropped.
  wd <- qc_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_report(wd, 'freqdata.count.after.clean', default_after_clean[1:14])
  write_report(wd, 'freqdata.count', default_raw[1:14])

  qc <- parse_pregsf90_qc(wd)

  expect_identical(qc$freq$snp, 1:14)
  expect_type(qc$freq$frequency, 'double')
  expect_identical(qc$excluded_snp$snp, 12L)
  expect_identical(qc$excluded_snp$exclusion_reason, 'Call Rate')
  expect_identical(qc$n_snp_total, 14L)
  expect_identical(qc$n_snp_passed, 13L)
  expect_identical(qc$n_snp_excluded, 1L)
})

test_that("a report without a dropped SNP has the same columns (#270)", {
  wd <- qc_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_report(wd, 'freqdata.count.after.clean', default_after_clean[1:11])
  write_report(wd, 'freqdata.count', default_raw[1:11])

  qc <- parse_pregsf90_qc(wd)

  expect_identical(names(qc$freq),
                   c('snp', 'frequency', 'exclusion_code', 'exclusion_reason'))
  expect_identical(qc$freq$snp, 1:11)
  expect_identical(qc$freq$exclusion_reason, rep('passed', 11))
  expect_null(qc$excluded_snp)
  expect_identical(qc$n_snp_passed, 11L)
  expect_identical(qc$n_snp_excluded, 0L)
})

test_that("a report giving the reason by its code is read (#270)", {

  ## The layout of the preGSf90 documentation: a code on every row, 0 for a
  ## SNP that passed. Not written by ver. 1.26. breedR labelled codes 5 and
  ## 7 "Mendelian error" and "High correlation"; they are now labelled with
  ## the names preGSf90 writes.
  wd <- qc_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  write_report(wd, 'freqdata.count.after.clean',
               c('1 0.30 0', '2 0.00 2', '3 0.43 0', '4 0.00 5'))

  qc <- parse_pregsf90_qc(wd)

  expect_identical(qc$excluded_snp$snp, c(2L, 4L))
  expect_identical(qc$excluded_snp$exclusion_code, c(2L, 5L))
  expect_identical(qc$excluded_snp$exclusion_reason, c('MAF', 'Mendelian_error'))
  expect_identical(qc$n_snp_passed, 2L)
})
