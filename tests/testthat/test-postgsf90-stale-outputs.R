### postgsf90(): outputs left by an earlier call on the same model (#237) ###

context("postgsf90() after an earlier call on the same model (#237)")

## postGSf90 writes snp_sol, chrsnp and snp_pred in the fit's directory on
## every run, and postgsf90() reads whichever of them is there after the run.
## postGSf90 1.89 can stop with exit status 0 and no "ERROR:" line, having
## written none of them: with which_weight = 99 it prints "Parser function
## error in custom SNP variance: ... Variable not found", and with
## extra_options = "chrinfo no_such_file" it prints the chrinfo format banner
## and stops. If an earlier call left those files, they were returned as this
## call's results, with no error.
##
## The binary is mocked: it writes the files a test names, with content the
## test knows, so what postgsf90() returns is checked against what this run
## wrote and not against breedR's own parser.

## A fit's directory as postgsf90() finds it after an earlier, successful call:
## the fit's own files plus the SNP results of that call, written an hour ago.
stale_dir <- function() {
  wd <- breedR_workdir()
  writeLines('solutions of the fit', file.path(wd, 'solutions'))
  writeLines(c('DATAFILE', 'data'), file.path(wd, 'parameters'))
  stale <- list(
    snp_sol  = c(paste('trait effect snp chr pos snp_effect weight',
                       'variance_explained var_a_hat'),
                 '1 2 1 1 1 -0.0138 0.0927 0 0',
                 '1 2 2 1 1  0.0472 1.1093 0 0'),
    chrsnp   = c('1 2 0.31 1 1 1', '1 2 1.05 2 1 1'),
    snp_pred = c('earlier call', '2', '1 0.5 -0.0138', '2 0.5 0.0472'))
  for (f in names(stale)) writeLines(stale[[f]], file.path(wd, f))
  ## older than any run started below, whichever way a run is told apart
  Sys.setFileTime(file.path(wd, names(stale)), Sys.time() - 3600)
  wd
}

fake_fit <- function(wd)
  structure(list(genomic = list(save_ginverse = TRUE), reml = list(dir = wd)),
            class = c('breedR', 'remlf90'))

## What postGSf90 1.89 printed last in the two clean stops of #237.
clean_stops <- list(
  which_weight = c(' Parser function error in custom SNP variance:', '',
                   ' Variable not found:                 '),
  chrinfo = c(' **     POS position (bp )                              **',
              ' ** Extra columns are possible                          **',
              ' *********************************************************'))

test_that("a postGSf90 run that writes nothing is an error, not the earlier call's results (#237)", {

  for (stop_out in clean_stops) {
    wd <- stale_dir()
    on.exit(unlink(wd, recursive = TRUE), add = TRUE)

    local_mocked_bindings(
      check_genomic_programs = function(...) TRUE,
      ## a run that writes no output file at all
      run_postgsf90 = function(dir, bin_path, par_name) stop_out,
      .package = 'breedR')

    ## On main this returns the earlier call's snp_sol, chrsnp and snp_pred.
    expect_error(postgsf90(fake_fit(wd)),
                 "postGSf90 failed to produce valid SNP solutions")
    ## the log of this run is where the message points
    expect_identical(readLines(file.path(wd, 'postgsf90.out')), stop_out)
  }
})

test_that("postgsf90() returns the SNP results this run wrote (#237)", {

  wd <- stale_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  ## Three SNPs, where the earlier call had two.
  sol <- c(paste('trait effect snp chr pos snp_effect weight',
                 'variance_explained var_a_hat'),
           '1 2 1 1 101 0.25 1.5 0 0',
           '1 2 2 1 202 -0.50 0.5 0 0',
           '1 2 3 2 303 0.75 1.0 0 0')
  chrsnp <- c('1 2 0.0625 1 1 101', '1 2 0.25 2 1 202', '1 2 0.5625 3 2 303')
  pred <- c('this call', '3', '1 0.4 0.25', '2 0.6 -0.5', '3 0.5 0.75')

  local_mocked_bindings(
    check_genomic_programs = function(...) TRUE,
    run_postgsf90 = function(dir, bin_path, par_name) {
      writeLines(sol, file.path(dir, 'snp_sol'))
      writeLines(chrsnp, file.path(dir, 'chrsnp'))
      writeLines(pred, file.path(dir, 'snp_pred'))
      'postGSf90 ran'
    }, .package = 'breedR')

  p <- postgsf90(fake_fit(wd))

  expect_identical(p$snp_sol$snp, 1:3)
  expect_identical(p$snp_sol$pos, c(101L, 202L, 303L))
  expect_equal(p$snp_sol$solution, c(0.25, -0.5, 0.75))
  expect_equal(p$snp_sol$weight, c(1.5, 0.5, 1.0))
  expect_identical(p$manhattan$snp, 1:3)
  expect_equal(p$manhattan$snp_effect, c(0.0625, 0.25, 0.5625))
  expect_identical(p$snp_pred, pred)
  expect_identical(p$dir, wd)
})

test_that("an output file this run did not write is not returned from an earlier call (#237)", {

  ## A run that wrote snp_sol and stopped before chrsnp and snp_pred. Every
  ## file postgsf90() reads must be this run's, not only snp_sol.
  wd <- stale_dir()
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  seen <- NULL
  local_mocked_bindings(
    check_genomic_programs = function(...) TRUE,
    run_postgsf90 = function(dir, bin_path, par_name) {
      seen <<- list.files(dir)
      writeLines(c(paste('trait effect snp chr pos snp_effect weight',
                         'variance_explained var_a_hat'),
                   '1 2 1 1 101 0.25 1.5 0 0'),
                 file.path(dir, 'snp_sol'))
      'postGSf90 ran'
    }, .package = 'breedR')

  p <- postgsf90(fake_fit(wd))

  expect_equal(p$snp_sol$solution, 0.25)
  ## On main these are the earlier call's two-SNP chrsnp and its snp_pred.
  expect_null(p$manhattan)
  expect_null(p$snp_pred)
  ## and the fit's own files are left alone
  expect_true(all(c('solutions', 'parameters') %in% seen))
})
