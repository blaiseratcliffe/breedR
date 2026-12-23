### Several fits from one renumf90() result (#313) ###
context("Fits from one renumf90() result do not inherit each other's options (#313)")

## No program is run: base::system2() is mocked, and keeps the parameter file
## that the program would have read. The expected files are written out here.

## renf90.par as RENUMF90 1.169 wrote it, for a mean and an animal effect, given
## OPTION conv_crit 1d-8. Some lines start or end with blanks.
renf90 <- c(
  '# BLUPF90 parameter file created by RENUMF90', 'DATAFILE', ' renf90.dat',
  'NUMBER_OF_TRAITS', '           1', 'NUMBER_OF_EFFECTS', '           2',
  'OBSERVATION(S)', '    1', 'WEIGHT(S)', ' ',
  'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]',
  ' 2         1 cross ', ' 3       124 cross ', 'RANDOM_RESIDUAL VALUES',
  '   10.047    ', ' RANDOM_GROUP', '     2', ' RANDOM_TYPE', ' add_an_upginb',
  ' FILE', 'renadd02.ped                     ', '(CO)VARIANCES', '   10.047    ',
  'OPTION conv_crit 1d-8')

## A folder with that file and a data file, read as renumf90() reads it
new_renum <- function(dat = c('1.5 1 1', '2.5 1 2')) {
  dir <- breedR_workdir('renum_313_')
  writeLines(renf90, file.path(dir, 'renf90.par'))
  writeLines(dat, file.path(dir, 'renf90.dat'))
  c(parse_renumf90(dir), list(dir = dir))
}

## Evaluate `calls` with the programs replaced by one that prints how many
## records it read and the last line of a finished gibbsf90+ run or, like gibbsf90+,
## stops with exit status 0 at a prior of two numbers. Returns the parameter file of
## each run.
parfiles_of <- function(calls) {
  bin <- breedR_workdir('bin_313_')
  gibbs <- if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'
  programs <- c(progsf90_files(breedR.os.type()), gibbs)
  file.create(file.path(bin, programs))
  old <- breedR.getOption('breedR.bin')
  breedR.setOption('breedR.bin', bin)
  on.exit({
    breedR.setOption('breedR.bin', old)
    unlink(bin, recursive = TRUE)
  })
  real_system2 <- base::system2
  seen <- list()
  local_mocked_bindings(
    system2 = function(command, args = character(), ..., input = NULL) {
      if (!basename(command) %in% programs)
        return(real_system2(command, args, ..., input = input))
      par <- if (is.null(input)) args[1] else input
      seen[[length(seen) + 1L]] <<- readLines(par)
      if ('OPTION prior 2 5' %in% readLines(par))
        return(' *** wrong number of parameters')
      c(sprintf('Read %d records in .28 s,  9 nonzeroes', length(readLines('renf90.dat'))),
        ' *** End program *** 12-22-2026  08h 02m 25s 476')
    }, .package = 'base')
  force(calls)
  seen
}
reml <- function(...) remlf90_from_renum(...)
gibbs <- function(...) gibbsf90_from_renum(..., n_samples = 10L, thin = 1L)
ai <- c('OPTION sol se', 'OPTION method VCE')

test_that("each remlf90_from_renum() call runs under RENUMF90's options and its own only (#313)", {
  rn <- new_renum()
  on.exit(unlink(rn$dir, recursive = TRUE), add = TRUE)
  par <- parfiles_of({
    reml(rn, progsf90.options = 'maxrounds 2')
    reml(rn)
    reml(rn, method = 'em')
    reml(rn, method = 'ai')
  })
  expect_length(par, 4L)
  expect_identical(par[[1]], c(renf90, ai, 'OPTION maxrounds 2'))
  expect_identical(par[[2]], c(renf90, ai))
  expect_identical(par[[3]], c(renf90, ai, 'OPTION EM-REML'))
  expect_identical(par[[4]], c(renf90, ai))
})

test_that("each gibbsf90_from_renum() call runs under RENUMF90's options and its own only (#313)", {
  rn <- new_renum()
  on.exit(unlink(rn$dir, recursive = TRUE), add = TRUE)
  par <- parfiles_of({
    gibbs(rn, prior = c(2, 50, -1, 50), seed = c(11L, 13L))
    gibbs(rn, seed = c(11L, 13L))
    gibbs(rn, seed = c(21L, 23L), progsf90.options = 'fact_pcg 1')
  })
  expect_length(par, 3L)
  expect_identical(par[[1]], c(renf90, 'OPTION prior 2 50 -1 50',
                               'OPTION seed 11 13', 'OPTION solution mean'))
  expect_identical(par[[2]], c(renf90, 'OPTION seed 11 13', 'OPTION solution mean'))
  expect_identical(par[[3]], c(renf90, 'OPTION seed 21 23', 'OPTION solution mean',
                               'OPTION fact_pcg 1'))
})

test_that("REML and Gibbs calls on one renumf90() result, a debug call and a reload do not mix (#313)", {
  rn <- new_renum()
  saved <- tempfile('renum_313_', fileext = '.rds')
  on.exit(unlink(c(rn$dir, saved), recursive = TRUE), add = TRUE)
  par <- parfiles_of({
    gibbs(rn, seed = c(11L, 13L))
    reml(rn, method = 'em')
    gibbs(rn, seed = c(21L, 23L))
    capture.output(reml(rn, method = 'em', debug = TRUE))
    saveRDS(rn, saved)
    reml(readRDS(saved))
  })
  expect_length(par, 4L)
  expect_identical(par[[2]], c(renf90, ai, 'OPTION EM-REML'))
  expect_identical(par[[3]], c(renf90, 'OPTION seed 21 23', 'OPTION solution mean'))
  expect_identical(par[[4]], c(renf90, ai))
})

test_that("a gibbsf90_from_renum() call stopped by its options does not stop the later ones (#313)", {
  rn <- new_renum()
  on.exit(unlink(rn$dir, recursive = TRUE), add = TRUE)
  msg <- list()
  try_gibbs <- function(...)
    msg[[length(msg) + 1L]] <<- tryCatch({
      gibbs(rn, seed = c(3L, 4L), ...)
      'finished'
    }, error = conditionMessage)
  par <- parfiles_of({
    try_gibbs(prior = c(2, 5))
    try_gibbs(prior = c(2, 5, -1, 5))
    try_gibbs()
  })
  expect_match(msg[[1]], 'wrong number of parameters', fixed = TRUE)
  expect_identical(msg[[2]], 'finished')
  expect_identical(msg[[3]], 'finished')
  expect_length(par, 3L)
  expect_identical(par[[2]], c(renf90, 'OPTION prior 2 5 -1 5', 'OPTION seed 3 4',
                               'OPTION solution mean'))
  expect_identical(par[[3]], c(renf90, 'OPTION seed 3 4', 'OPTION solution mean'))
})

## What a call on a renf90.par with these lines does: the error message, or
## 'no error', the parameter files that were run, and the file afterwards
call_on <- function(f, lines) {
  rn <- new_renum()
  on.exit(unlink(rn$dir, recursive = TRUE))
  writeLines(lines, rn$par_file)
  msg <- 'no error'
  par <- parfiles_of(tryCatch(f(rn), error = function(e) msg <<- conditionMessage(e)))
  list(msg = msg, par = par, file = readLines(rn$par_file))
}

test_that("a renf90.par that another renumf90() call wrote, or that was edited, is refused (#313)", {
  changed <- list(
    ## the animal effect read from another column of the data
    replace(renf90, 14, ' 4       124 cross '),
    ## RENUMF90's own option taken out, and other lines than options added
    head(renf90, -1),
    c(renf90, 'OPTION sol se', ' RANDOM_GROUP', '     1'))
  for (f in list(reml, gibbs, function(rn) validate_prediction(rn, 5L)))
    for (lines in changed) {
      got <- call_on(f, lines)
      expect_match(got$msg, "Run renumf90() again, with a 'dir' of its own", fixed = TRUE)
      expect_length(got$par, 0L)
      expect_identical(got$file, lines)
    }
})

test_that("OPTION lines and empty lines at the end of renf90.par are dropped (#313)", {
  got <- call_on(reml, c(renf90, '', 'OPTION maxrounds 2', '  OPTION EM-REML', 'OPTION ', '  '))
  expect_identical(got$msg, 'no error')
  expect_identical(got$par, list(c(renf90, ai)))
  expect_identical(got$file, c(renf90, ai))
})

test_that("validate_prediction() does not run under an earlier fit's options (#313)", {
  rn <- new_renum(c('1.5 1 4', '2.5 1 5'))
  on.exit(unlink(rn$dir, recursive = TRUE), add = TRUE)
  parfiles_of(reml(rn, method = 'em', progsf90.options = 'maxrounds 2'))
  local_mocked_bindings(
    run_blupf90_in_dir = function(dir, ...) {
      writeLines('trait/effect level  solution', file.path(dir, 'solutions'))
      'Read 2 records in .28 s,  9 nonzeroes'
    },
    validationf90 = function(...) NULL,
    .package = 'breedR')
  suppressMessages(validate_prediction(rn, validation_ids = 5L))
  for (d in c('validation_whole', 'validation_partial'))
    expect_identical(readLines(file.path(rn$dir, d, 'renf90.par')), c(renf90, ai))
})
