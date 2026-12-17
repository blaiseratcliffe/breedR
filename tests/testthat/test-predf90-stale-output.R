### predf90(): predictions left by an earlier call in the same directory (#273) ###

context("predf90() after an earlier call in the same directory (#273)")

## predf90 writes its predictions to `outfile` (SNP_predictions) in the fit's
## directory, and predf90() read whatever file of that name was there after a
## clean exit. predf90 2.04 can exit 0 with no "ERROR:" line and write nothing:
## given a SNP file with 150 SNPs after a fit on 200 it prints "number of SNP in
## old and new genotype files different" and stops. The predictions of the
## earlier call were then returned as this call's, for the earlier call's
## animals, with no error.
##
## The binary is mocked (run_predf90(), the one call to it, run with the fit's
## directory as working directory, as the binary is): it writes the file a test
## names, with content the test knows, so what predf90() returns is checked
## against what this run wrote and not against predf90()'s own reading.

## A fit's directory as predf90() finds it after an earlier, successful call:
## postGSf90's snp_pred and snp_var_1_1, a fit file, and the earlier call's
## predictions for animals 9001-9003, written an hour ago.
earlier_dir <- function() {
  wd <- breedR_workdir()
  writeLines('solutions of the fit', file.path(wd, 'solutions'))
  writeLines(c('snp_pred of postGSf90', '2'), file.path(wd, 'snp_pred'))
  writeLines('1 1 1.0', file.path(wd, 'snp_var_1_1'))
  writeLines(c(' 9001  1.00       0.65085328    ',
               ' 9002  1.00        1.3513502    ',
               ' 9003  1.00      -0.11878400    '),
             file.path(wd, 'SNP_predictions'))
  Sys.setFileTime(file.path(wd, 'SNP_predictions'), Sys.time() - 3600)
  wd
}

## predf90() checks that the binary is installed and copies it into the
## directory; an empty file stands in for it.
fake_bin <- function() {
  bin <- breedR_workdir('fake_bin_')
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'predf90.exe'
                             else 'predf90'))
  bin
}

## This call's animals, none of them the earlier call's.
new_snp_file <- function(wd) {
  f <- file.path(dirname(wd), paste0(basename(wd), '_new.txt'))
  write_snp_file(matrix(c(0L, 1L, 2L, 1L, 2L, 0L), 3), ids = 9101:9103,
                 file = f)
  f
}

## What predf90 2.04 printed last before stopping without writing anything.
predf90_mismatch <- c(
  ' The genotype file contains     150 SNP starting from position   7',
  ' number of SNP in old and new genotype files different',
  '         200', '         150')

test_that("a predf90 run that writes nothing is an error, not the earlier call's predictions (#273)", {

  wd <- earlier_dir()
  snp <- new_snp_file(wd)
  on.exit(unlink(c(wd, snp), recursive = TRUE), add = TRUE)
  bin <- fake_bin()
  old_bin <- breedR.getOption('breedR.bin')
  breedR.setOption('breedR.bin', bin)
  on.exit({
    breedR.setOption('breedR.bin', old_bin)
    unlink(bin, recursive = TRUE)
  }, add = TRUE)

  local_mocked_bindings(
    ## a run that exits 0 and writes no output file
    run_predf90 = function(predf90_name, args) predf90_mismatch,
    .package = 'breedR')

  ## Without the fix this returns the earlier call's animals 9001-9003.
  expect_error(predf90(snp, dir = wd),
               "predf90 did not produce output file 'SNP_predictions'",
               fixed = TRUE)
  ## the earlier call's file is gone, so nothing can read it as this call's
  expect_false(file.exists(file.path(wd, 'SNP_predictions')))
  ## and the log of this run is where the message points
  expect_identical(readLines(file.path(wd, 'predf90.out')), predf90_mismatch)
})

test_that("predf90() returns the animals and values this run wrote (#273)", {

  wd <- earlier_dir()
  snp <- new_snp_file(wd)
  on.exit(unlink(c(wd, snp), recursive = TRUE), add = TRUE)
  bin <- fake_bin()
  old_bin <- breedR.getOption('breedR.bin')
  breedR.setOption('breedR.bin', bin)
  on.exit({
    breedR.setOption('breedR.bin', old_bin)
    unlink(bin, recursive = TRUE)
  }, add = TRUE)

  ## what this run writes, in predf90's layout
  written <- c(' 9101  1.00       0.25000000    ',
               ' 9102  0.50       -1.5000000    ',
               ' 9103  1.00        2.7500000    ')
  seen <- NULL
  local_mocked_bindings(
    run_predf90 = function(predf90_name, args) {
      seen <<- list(files = list.files('.'), args = args)
      writeLines(written, args[which(args == '--outfile') + 1L])
      'predf90 ran'
    }, .package = 'breedR')

  p <- predf90(snp, dir = wd)

  ## The binary was asked for this call's SNP file and output name ...
  expect_identical(seen$args[which(seen$args == '--snpfile') + 1L],
                   basename(snp))
  expect_identical(seen$args[which(seen$args == '--outfile') + 1L],
                   'SNP_predictions')
  ## ... with the earlier call's predictions already gone, and only them:
  ## postGSf90's files, the fit's and this call's SNP file are left alone.
  expect_false('SNP_predictions' %in% seen$files)
  expect_true(all(c('solutions', 'snp_pred', 'snp_var_1_1', basename(snp))
                  %in% seen$files))

  ## What is returned is what the binary wrote, row for row.
  fields <- strsplit(trimws(written), ' +')
  expect_identical(p$id, as.integer(vapply(fields, `[`, '', 1L)))
  expect_identical(p$id, 9101:9103)
  expect_equal(p$call_rate, c(1, 0.5, 1))
  expect_equal(p$dgv, c(0.25, -1.5, 2.75))
  expect_identical(names(p), c('id', 'call_rate', 'dgv'))
})
