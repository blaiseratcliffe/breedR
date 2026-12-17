### postgsf90(): the window segments postGSf90 writes (#233) ###

context("postgsf90() returns the window segments postGSf90 writes (#233)")

## With OPTION windows_variance or windows_variance_mbp, postGSf90 1.89 writes
## the definition of every window it used to a file named windows_segments
## (with an s; the UGA readme documents it as windows_segment). breedR read
## windows_segment, which postGSf90 1.89 never writes, so $window_segments was
## never returned, and the pre-run cleanup of #223/#237 never removed the file.
##
## The binary is mocked: it writes the file a test names, with content the
## test knows, so what postgsf90() returns is checked against those lines and
## not against breedR's own parser. The columns, per the readme and checked on
## a run with a two-chromosome map (100 SNPs each, 50 kb apart from 100 kb):
## label, number of SNPs in the window, first and last SNP (postGSf90's number:
## the place in the map sorted by chromosome, position and SNP_ID), window id
## chr_Mb of the first SNP, and chr_bp of the first and last SNP.

fake_fit <- function(wd)
  structure(list(genomic = list(save_ginverse = TRUE), reml = list(dir = wd)),
            class = c('breedR', 'remlf90'))

fit_dir <- function() {
  wd <- breedR_workdir()
  writeLines('solutions of the fit', file.path(wd, 'solutions'))
  writeLines(c('DATAFILE', 'data'), file.path(wd, 'parameters'))
  wd
}

## what postGSf90 1.89 writes on every run
write_snp_results <- function(dir) {
  writeLines(c(paste('trait effect snp chr pos snp_effect weight',
                     'variance_explained var_a_hat'),
               '1 2 1 1 100000 0.1057613 3.436989 11.05419 0',
               '1 2 2 1 150000 -0.6209078E-01 1.180975 11.15819 0'),
             file.path(dir, 'snp_sol'))
  writeLines(c('1 2 0.31 1 1 100000', '1 2 1.05 2 1 150000'),
             file.path(dir, 'chrsnp'))
  writeLines('1 0.5 0.1057613', file.path(dir, 'snp_pred'))
}

## Six of the 200 lines postGSf90 1.89 wrote to windows_segments with
## windows_variance = 10 (moving windows) on that map: the first two, the two
## where the windows start to shrink at the end of chromosome 1, and the last
## two of chromosome 2. Verbatim, padding included.
segments <- c(
  'window        10         1        10 1_0 1_100000 1_550000',
  'window        10         2        11 1_0 1_150000 1_600000',
  'window        10        91       100 1_4 1_4600000 1_5050000',
  'window         9        92       100 1_4 1_4650000 1_5050000',
  'window         2       199       200 2_5 2_5000000 2_5050000',
  'window         1       200       200 2_5 2_5050000 2_5050000')

test_that("postgsf90() returns the windows_segments file postGSf90 wrote (#233)", {

  wd <- fit_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  local_mocked_bindings(
    check_genomic_programs = function(...) TRUE,
    run_postgsf90 = function(dir, bin_path, par_name) {
      write_snp_results(dir)
      writeLines(segments, file.path(dir, 'windows_segments'))
      'postGSf90 ran'
    }, .package = 'breedR')

  p <- postgsf90(fake_fit(wd), windows_variance = 10)
  ws <- p$window_segments

  ## On main this is NULL: breedR looked for windows_segment.
  expect_true(is.data.frame(ws))
  expect_identical(names(ws), c('label', 'window_size', 'start_snp',
                                'end_snp', 'window_id', 'start_pos',
                                'end_pos'))
  ## one row per line, each field where the file has it
  expect_identical(
    do.call(paste, lapply(ws, as.character)),
    gsub(' +', ' ', segments))
  ## the counts are numbers, read as such
  expect_identical(ws$window_size, c(10L, 10L, 10L, 9L, 2L, 1L))
  expect_identical(ws$start_snp, c(1L, 2L, 91L, 92L, 199L, 200L))
  expect_identical(ws$end_snp, c(10L, 11L, 100L, 100L, 200L, 200L))
  expect_identical(as.character(ws$start_pos),
                   c('1_100000', '1_150000', '1_4600000', '1_4650000',
                     '2_5000000', '2_5050000'))
})

test_that("postgsf90() removes an earlier call's windows_segments before the run (#233)", {

  ## The directory after postgsf90(windows_variance = 10). A later call
  ## without windows writes no windows_segments, so the earlier one must go
  ## before the run, as windows_variance and chrsnpvar do (#223).
  wd <- fit_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  writeLines(segments, file.path(wd, 'windows_segments'))

  seen <- NULL
  local_mocked_bindings(
    check_genomic_programs = function(...) TRUE,
    run_postgsf90 = function(dir, bin_path, par_name) {
      seen <<- list.files(dir)
      write_snp_results(dir)
      'postGSf90 ran'
    }, .package = 'breedR')

  p <- postgsf90(fake_fit(wd))

  ## On main the file is still there when postGSf90 runs.
  expect_false('windows_segments' %in% seen)
  expect_null(p$window_segments)
  ## the fit's own files are left alone
  expect_true(all(c('solutions', 'parameters') %in% seen))
})
