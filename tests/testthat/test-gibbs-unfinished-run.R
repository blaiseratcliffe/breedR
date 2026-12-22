### gibbsf90() when gibbsf90+ stops before the end of its run (#301) ###
context("gibbsf90() and runs that gibbsf90+ does not finish (#301)")

## gibbsf90+ is never run: base::system2() is mocked, and writes and prints what
## the binary (ver. 3.24) wrote and printed. It exits 0 in every case below.
gibbs_name <- if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'
end_line <- ' *** End program *** 12-22-2026  08h 02m 25s 476'
samples <- c('      -1       2       4', '    1    2    2    1    1',
             '    2    0    0    1    1', '       1       2',
             '   1.153       2.142    ')
solutions <- c('trait/effect level  solution        SD',
               '   1   1         1         10.50          0.50',
               '   1   2         1          0.25          0.10')
dat <- data.frame(y = c(1.2, 0.3, 2.1, 1.7, 0.9, 1.1), g = factor(rep(1:2, 3)))

## A folder with an empty file in place of the binary, which is only looked for
bin_dir <- function() {
  bin <- breedR_workdir()
  file.create(file.path(bin, gibbs_name))
  bin
}

## Evaluate a call with gibbsf90+ replaced by one that prints `out` and writes
## `files` (a named list of lines) in its folder. Returns the result (NULL after
## an error), the error's message, and whether gibbsf90+ was reached.
with_gibbs <- function(call, out, files = list()) {
  real_system2 <- base::system2
  ran <- FALSE
  local_mocked_bindings(
    system2 = function(command, ...) {
      if (basename(command) != gibbs_name) return(real_system2(command, ...))
      ran <<- TRUE
      for (f in names(files)) writeLines(files[[f]], f)
      out
    }, .package = 'base')
  msg <- 'no error'
  res <- tryCatch(suppressMessages(call),
                  error = function(e) { msg <<- conditionMessage(e); NULL })
  list(res = res, msg = msg, ran = ran)
}
fit <- function(bin, ...)
  gibbsf90(y ~ 1, random = ~ g, data = dat, n_samples = 10L, thin = 1L,
           breedR.bin = bin, ...)

test_that("gibbsf90(cont = TRUE) stops before gibbsf90+ runs, rather than returning no samples (#301)", {
  bin <- bin_dir()
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  ## what gibbsf90+ prints, in a new folder, for each value of save_samples
  refusal <- ' ??? cannot specify both cont and solutions or fixed_var at the same time'
  absent <- '!!! Error on last_solutions file !!!'
  ## the same message for every refused value, so it must not name one
  wording <- paste0("^'cont' must be FALSE: continuing a previous run is not ",
                    "supported, .* new folder, .* larger 'n_samples'\\.$")

  for (x in list(list(refusal, 'mean'), list(absent, NULL))) {
    got <- with_gibbs(fit(bin, cont = TRUE, save_samples = x[[2]]), x[[1]])
    expect_match(got$msg, wording)
    expect_false(got$ran)
  }
  ## any other value than FALSE or NULL is refused too, and with no binary to run
  for (x in list(0, 1, NA, 'yes', 'FALSE', c(FALSE, FALSE)))
    expect_match(with_gibbs(fit(file.path(bin, 'absent'), cont = x), '')$msg,
                 wording)

  ## and FALSE, NULL and the default still run
  for (arg in list(list(cont = FALSE), list(cont = NULL), list())) {
    ok <- with_gibbs(do.call(fit, c(list(bin), arg)), end_line,
                     list(gibbs_samples = samples, final_solutions = solutions))
    expect_true(ok$ran)
    expect_identical(dim(ok$res$samples), c(1L, 2L))
  }
})

test_that("gibbsf90() stops with the program's message when gibbsf90+ exits 0 before its end (#301)", {
  bin <- bin_dir()
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  ## last lines of real runs that wrote no samples and no solutions
  stops <- c(' R  Matrix not positive definite',
             ' !!!Out of range: check the categorical data!!!           1           1',
             ' !!! error on # categorical traits !!!',
             ' *** wrong number of parameters',
             ' Matrix not semipositive-definite, row            1')
  for (s in stops) {
    got <- with_gibbs(fit(bin), c('     GIBBSF90+ ver. 3.24', s))
    expect_match(got$msg, trimws(s), fixed = TRUE)
  }
})

test_that("gibbsf90() does not return the rounds of a chain that gibbsf90+ stopped part-way (#301)", {
  bin <- bin_dir()
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  ## A real chain of 600 rounds that stopped in round 169, exit status 0: its
  ## first two rounds, which read as the samples of a whole run would
  d <- data.frame(y1 = dat$y, y2 = c(0.4, 1.9, 0.2, 1.1, 2.3, 0.8), g = dat$g)
  V <- matrix(c(1.01, 1, 1, 1.01), 2)
  part <- c('      -1       6       4', '    1    2    2    1    1',
            '    2    2    2    1    2', '    3    2    2    2    2',
            '    4    0    0    1    1', '    5    0    0    1    2',
            '    6    0    0    2    2',
            '       1       6',
            '  0.4367      0.4263      0.4178       1.091       1.090       1.090    ',
            '       2       6',
            '  0.3425      0.3314      0.3213      0.8316      0.8297      0.8280    ')
  stopped <- c('         169  rounds',
               '  Matrix not semipositive-definite, row            2')
  run <- function(out)
    with_gibbs(gibbsf90(cbind(y1, y2) ~ 1, random = ~ g, data = d,
                        var.ini = list(g = V, residuals = V), n_samples = 600L,
                        thin = 1L, breedR.bin = bin),
               out, list(gibbs_samples = part, fort.99 = c('1.5', '1.4')))

  got <- run(stopped)
  expect_true(got$ran)
  expect_null(got$res)
  expect_match(got$msg, 'stopped before the end of its run', fixed = TRUE)
  expect_match(got$msg, 'Matrix not semipositive-definite, row            2',
               fixed = TRUE)

  ## The same files are the samples of a run that reached its end
  expect_identical(dim(run(c(stopped[1], end_line))$res$samples), c(2L, 6L))
})

test_that("gibbsf90_from_renum() does not return an earlier run's files when gibbsf90+ stops (#301)", {
  bin <- bin_dir()
  dir <- breedR_workdir()
  old <- breedR.getOption('breedR.bin')
  breedR.setOption('breedR.bin', bin)
  on.exit({
    breedR.setOption('breedR.bin', old)
    unlink(c(bin, dir), recursive = TRUE)
  }, add = TRUE)
  par <- file.path(dir, 'renf90.par')
  writeLines(c('DATAFILE', 'renf90.dat'), par)
  writeLines(samples, file.path(dir, 'gibbs_samples'))
  writeLines(solutions, file.path(dir, 'final_solutions'))

  got <- with_gibbs(gibbsf90_from_renum(list(par_file = par, dir = dir, par_content = readLines(par)),
                                        n_samples = 10L),
                    ' There is no such data file: renf90.dat')
  expect_true(got$ran)
  expect_match(got$msg, 'There is no such data file', fixed = TRUE)
  ## the message names the folder, which holds the program's output
  expect_match(got$msg, dir, fixed = TRUE)
  expect_true(file.exists(file.path(dir, 'gibbsf90.out')))

  ## a run that reaches its end is returned
  ok <- with_gibbs(gibbsf90_from_renum(list(par_file = par, dir = dir, par_content = readLines(par)),
                                        n_samples = 10L),
                   end_line)$res
  expect_identical(dim(ok$samples), c(1L, 2L))
  expect_identical(nrow(ok$solutions), 2L)
})

test_that("a finished run without samples, or without solutions, is still returned (#301)", {
  bin <- bin_dir()
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)

  ## fixed_var: gibbs_samples is empty
  fv <- with_gibbs(fit(bin, fixed_var = 'mean'), end_line,
                   list(gibbs_samples = character(0), final_solutions = solutions))$res
  expect_null(fv$samples)
  expect_identical(nrow(fv$solutions), 2L)

  ## save_samples = NULL: no final_solutions
  nosol <- with_gibbs(fit(bin, save_samples = NULL), end_line,
                      list(gibbs_samples = samples))$res
  expect_null(nosol$solutions)
  expect_identical(dim(nosol$samples), c(1L, 2L))

  ## both, when no round is stored either: a list, not an error
  none <- with_gibbs(fit(bin, save_samples = NULL), end_line,
                     list(gibbs_samples = character(0)))
  expect_identical(none$msg, 'no error')
  expect_null(none$res$samples)
  expect_null(none$res$solutions)
})
