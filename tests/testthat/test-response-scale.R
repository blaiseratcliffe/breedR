### Response of small or large scale (#344) ###
context("Response of small or large scale (#344)")

## BLUPF90+ 2.73 holds quantities in the units of the variances against fixed
## limits. An AI-REML run ends when the mean absolute step of the variances is below
## sqrt(conv_crit) = 1e-6: a relative step of 1e-7 for a variance of 10. A pivot of
## the AI matrix, of the order of 1/variance^2, is 0 below tol = 1e-12. The expected
## values are those two rules written out for each variance, not the code's own.
## No program is run.

## 40 responses with a mean of 50 and a variance of exactly v
resp <- function(v) { z <- as.vector(scale(sin(1:40))); 50 * sqrt(v) + z * sqrt(v) }
plain <- c('sol se', 'method VCE')

## The options remlf90() writes to the parameter file, and its warnings of class
## breedR_response_scale; the fit stops there
options_of <- function(...) {
  local_mocked_bindings(
    check_progsf90 = function(...) TRUE,
    write.progsf90 = function(pf90, dir)
      stop(structure(class = c('model_reached', 'error', 'condition'),
                     list(message = 'reached', call = NULL, options = pf90$parameter$options))),
    .package = 'breedR')
  msgs <- character(0)
  opts <- withCallingHandlers(
    tryCatch(suppressMessages(remlf90(...)), model_reached = function(e) e$options),
    breedR_response_scale = function(w) {
      msgs <<- c(msgs, conditionMessage(w)); invokeRestart('muffleWarning') })
  list(options = opts, warnings = msgs)
}
one <- function(v, ...) options_of(y ~ 1, random = ~ g, data = data.frame(y = resp(v), g = gl(8, 5)), ...)
two <- function(v1, v2, ...)
  options_of(cbind(a, b) ~ 1, random = ~ g, ...,
             data = data.frame(a = resp(v1), b = rev(resp(v2)), g = gl(8, 5)))
value <- function(x, name) as.numeric(sub('^[a-z_]+ ', '', grep(paste0('^', name, ' '), x$options, value = TRUE)))

test_that("a response of ordinary scale is fitted with BLUPF90+'s own limits", {
  for (v in c(0.011, 1, 12, 9e4)) {
    expect_identical(one(v)$options, plain)
    expect_length(one(v)$warnings, 0L)
  }
  ## the mean step is over both traits, so one small trait changes nothing
  expect_identical(two(1e-4, 12)$options, plain)
})

test_that("a trait with values near the limit of the pivots gets those, not the step", {
  x <- two(1e-6, 12)
  expect_length(value(x, 'conv_crit'), 0L)
  for (o in c('tol', 'set_eig')) expect_equal(value(x, o), 1e-12 * 1e-6 / 10, tolerance = 1e-2)
})

test_that("the step that ends an AI-REML run follows a small response", {
  for (v in c(1e-6, 1e-4, 5e-3)) {
    crit <- value(one(v), 'conv_crit')
    expect_length(crit, 1L)
    expect_equal(sqrt(crit) / v, 1e-7, tolerance = 1e-2)
  }
  ## with two traits, that of the larger variance
  expect_equal(sqrt(value(two(1e-6, 1e-4), 'conv_crit')) / 1e-4, 1e-7, tolerance = 1e-2)
})

test_that("the pivots taken as zero follow a large response", {
  for (v in c(2e5, 5e6)) {
    for (o in c('tol', 'set_eig'))
      expect_equal(value(one(v), o) * v^2, 1e-12 * 10^2, tolerance = 1e-2)
    expect_length(value(one(v), 'conv_crit'), 0L)
  }
  ## a single large trait among others is enough
  expect_equal(value(two(5e6, 12), 'tol') * 5e6^2, 1e-12 * 10^2, tolerance = 1e-2)
})

test_that("EM-REML gets the limits of the pivots only, and only for a large response", {
  em <- c(plain, 'EM-REML')
  expect_identical(one(1e-5, method = 'em')$options, em)
  expect_identical(one(5e6, method = 'em')$options[1:3], em)
  expect_equal(value(one(5e6, method = 'em'), 'tol') * 5e6^2, 1e-10, tolerance = 1e-2)
})

test_that("an option the user gives is the user's", {
  x <- one(1e-5, progsf90.options = c('conv_crit 1e-10', 'maxrounds 50'))
  expect_identical(grep('^conv_crit', x$options, value = TRUE), 'conv_crit 1e-10')
  expect_length(value(x, 'tol'), 1L)
})

test_that("responses equal to the user's code for missing do not count", {
  y <- resp(1e-4); y[c(3, 17)] <- -99
  x <- options_of(y ~ 1, random = ~ g, data = data.frame(y, g = gl(8, 5)),
                  progsf90.options = 'missing -99')
  expect_equal(sqrt(value(x, 'conv_crit')) / 1e-4, 1e-7, tolerance = .1)
})

test_that("beyond the range where that was found to be enough, remlf90() warns and names the factor", {
  x <- one(4e8)
  expect_identical(x$options, plain)
  expect_length(x$warnings, 1L)
  expect_match(x$warnings, 'variance of the response is 4e+08: multiply it by 1e-04', fixed = TRUE)
  expect_match(one(4e-10)$warnings, 'multiply it by 1e+05', fixed = TRUE)
  expect_match(two(12, 4e8)$warnings, "variance of 'b' is 4e+08: multiply it by 1e-04", fixed = TRUE)
  ## EM-REML gives the variances of a small response
  expect_length(one(4e-10, method = 'em')$warnings, 0L)
  ## the response multiplied by the factor is in the plain range
  expect_identical(one(4e8 * 1e-4^2)$options, plain)
})

test_that("a grid of AR rho values warns once", {
  d <- data.frame(expand.grid(r = 1:8, c = 1:5), y = resp(4e8))
  msgs <- 0L
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        write.progsf90 = function(...) stop('no program here'), .package = 'breedR')
  withCallingHandlers(
    expect_error(suppressMessages(remlf90(y ~ 1, data = d, spatial = list(
      model = 'AR', coordinates = d[, c('r', 'c')], rho = expand.grid(c(.3, .8), c(.3, .8))))),
      'All rho combinations failed'),
    warning = function(w) {
      if (inherits(w, 'breedR_response_scale')) msgs <<- msgs + 1L
      invokeRestart('muffleWarning') })
  expect_identical(msgs, 1L)
})

test_that("remlf90_from_renum() does the same, from the data file of RENUMF90", {
  ## renf90.par as RENUMF90 1.169 writes it, for two traits, a mean and a random term
  par <- c('DATAFILE', ' renf90.dat', 'NUMBER_OF_TRAITS', '           2', 'NUMBER_OF_EFFECTS',
           '           2', 'OBSERVATION(S)', '    1    2', 'WEIGHT(S)', ' ',
           'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]',
           ' 3 3         1 cross ', ' 4 4         8 cross ', 'RANDOM_RESIDUAL VALUES', '   1  0', '   0  1')
  dir <- breedR_workdir('renum_344_'); bin <- breedR_workdir('bin_344_')
  file.create(file.path(bin, progsf90_files(breedR.os.type())))
  old <- breedR.getOption('breedR.bin'); breedR.setOption('breedR.bin', bin)
  on.exit({ breedR.setOption('breedR.bin', old); unlink(c(dir, bin), recursive = TRUE) })
  run <- function(v1, v2, ...) {
    ## 0 is the code for missing without an option
    y <- cbind(resp(v1), rev(resp(v2))); y[5, 1] <- 0
    writeLines(par, file.path(dir, 'renf90.par'))
    writeLines(paste(format(y[, 1], digits = 12), format(y[, 2], digits = 12), 1, rep(1:8, each = 5)),
               file.path(dir, 'renf90.dat'))
    rn <- c(parse_renumf90(dir), list(dir = dir)); seen <- NULL
    local_mocked_bindings(system2 = function(command, ..., input = NULL) {
      seen <<- readLines(input)
      c(' Read 40 records in .28 s,  9 nonzeroes', ' In round 1') }, .package = 'base')
    msgs <- character(0)
    withCallingHandlers(remlf90_from_renum(rn, ...), breedR_response_scale = function(w) {
      msgs <<- c(msgs, conditionMessage(w)); invokeRestart('muffleWarning') })
    list(options = sub('^OPTION ', '', grep('^OPTION', seen, value = TRUE)), warnings = msgs)
  }
  expect_identical(run(12, 3)$options, plain)
  x <- run(1e-4, 1e-5)
  expect_equal(sqrt(value(x, 'conv_crit')) / 1e-4, 1e-7, tolerance = .1)
  expect_equal(value(run(12, 5e6), 'tol') * 5e6^2, 1e-10, tolerance = 1e-2)
  expect_match(run(12, 4e8)$warnings, 'variance of trait 2 is 4e+08: multiply it by 1e-04', fixed = TRUE)
  expect_identical(run(1e-4, 1e-5, progsf90.options = c('conv_crit 1d-9', 'tol 1d-9', 'set_eig 1d-9'))$options,
                   c(plain, 'conv_crit 1d-9', 'tol 1d-9', 'set_eig 1d-9'))
})

## remlf90_from_renum() runs on files that breedR did not always write. `lines` is
## renf90.dat, NULL for a file that is not there, and `opts` are lines added to
## the parameter file. The program is replaced; what it gets, what is warned of
## and the error are returned.
renum_run <- function(lines, opts = NULL, ..., md5 = TRUE, column = 1, read = 40) {
  par <- c('DATAFILE', ' renf90.dat', 'NUMBER_OF_TRAITS', '           1', 'NUMBER_OF_EFFECTS',
           '           1', 'OBSERVATION(S)', paste0('    ', column), 'WEIGHT(S)', ' ',
           'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]',
           ' 2         1 cross ', 'RANDOM_RESIDUAL VALUES', '   1', opts)
  dir <- breedR_workdir('renum_344_'); bin <- breedR_workdir('bin_344_')
  file.create(file.path(bin, progsf90_files(breedR.os.type())))
  old <- breedR.getOption('breedR.bin'); breedR.setOption('breedR.bin', bin)
  on.exit({ breedR.setOption('breedR.bin', old); unlink(c(dir, bin), recursive = TRUE) })
  writeLines(par, file.path(dir, 'renf90.par'))
  if (!is.null(lines)) writeLines(lines, file.path(dir, 'renf90.dat'), useBytes = TRUE)
  renum <- list(par_file = file.path(dir, 'renf90.par'), par_content = par, dir = dir,
                md5 = if (md5) renum_md5(par, dir))
  seen <- NULL
  local_mocked_bindings(system2 = function(command, ..., input = NULL) {
    seen <<- readLines(input)
    c(paste(' Read', read, 'records in .28 s,  9 nonzeroes'), ' In round 1') }, .package = 'base')
  warned <- character(0)
  error <- withCallingHandlers(
    tryCatch({ remlf90_from_renum(renum, ...); NULL }, error = conditionMessage),
    warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart('muffleWarning') })
  list(options = sub('^OPTION ', '', grep('^OPTION', seen, value = TRUE, useBytes = TRUE)),
       warnings = warned, error = error)
}
## A response of variance v and the column of the one effect
records <- function(v, text = function(x) format(x, digits = 12), y = resp(v)) paste(text(y), 1)
## The program is run as on main: no option for the scale, no warning, no error
as_on_main <- function(x, opts = character(0)) {
  expect_null(x$error)
  expect_identical(x$options, c(sub('^OPTION ', '', opts), plain))
  expect_identical(x$warnings, character(0))
}
latin1 <- rawToChar(as.raw(c(0x63, 0x61, 0x66, 0xe9)))   # cafe, with an accent

test_that("remlf90_from_renum() reads the variance from the forms that RENUMF90 writes", {
  small <- function(x) expect_equal(sqrt(value(x, 'conv_crit')) / 1e-4, 1e-7, tolerance = .1)
  for (text in list(function(x) paste0(format(x, digits = 12), ','),
                    function(x) sub('e', 'D', sprintf('%.12e', x)),
                    function(x) sub('e', 'd', sprintf('%.12e,', x))))
    small(renum_run(records(1e-4, text)))
  ## blank lines
  small(renum_run(c(records(1e-4), '', '  ')))
  ## text that is not UTF-8 in a column that the model does not use
  x <- renum_run(paste(records(1e-4), latin1))
  small(x)
  expect_identical(x$warnings, character(0))
})

test_that("remlf90_from_renum() passes no option and gives no warning where it finds no variance", {
  ## each of these is far outside the plain range but for what is wrong with it
  for (v in c(1e-4, 4e8)) {
    for (bad in c('abc', '12,5', 'Inf', 'NA', '0x10', latin1)) {
      lines <- records(v)
      lines[7] <- paste(bad, 1)
      as_on_main(renum_run(lines))
    }
    ## lines without the field of the trait
    as_on_main(renum_run(records(v), column = 3))
    ## a code for missing that cannot be read
    for (code in c('OPTION missing abc', 'OPTION missing 1e20'))
      as_on_main(renum_run(records(v), opts = code), code)
  }
  ## a single record
  as_on_main(renum_run(records(1)[1], read = 1))
})

test_that("an empty or missing renf90.dat fails as it did", {
  x <- renum_run(character(0))
  expect_match(x$error, "The program read 40 of the 0 records of the data")
  expect_identical(x$warnings, character(0))
  x <- renum_run(NULL, md5 = FALSE)
  expect_match(x$error, 'cannot open')
  ## the warnings of R and of breedR that the call had before
  expect_length(grep('checksums', x$warnings), 1L)
  expect_length(grep("cannot open file 'renf90.dat'", x$warnings), 1L)
  expect_length(x$warnings, 2L)
})

test_that("postGSf90 does not get the options of the REML solver (#344)", {
  par <- c('OPTION SNP_file x', 'OPTION conv_crit 1e-20', 'OPTION tol 1e-16', 'OPTION set_eig 1e-16')
  expect_identical(postgs_parameters(par, 'windows_variance 10'),
                   c('OPTION SNP_file x', 'OPTION readGInverse', 'OPTION windows_variance 10'))
  ## the BLUP pass solves the same equations: it keeps the limits of the pivots
  expect_identical(blup_snp_parameters(par),
                   c('OPTION SNP_file x', 'OPTION tol 1e-16', 'OPTION set_eig 1e-16', 'OPTION method BLUP',
                     'OPTION snp_p_value'))
})

## A run also ends when delta convergence= is below sqrt(conv_crit). Under the
## criterion of a small response that is the rule that ends it, with convergence=
## above the criterion: at the round of the limit it has converged all the same.
## The lines are those of BLUPF90+ 2.73.
test_that("a run that ended by the step of its variances is not one that stopped at its limit (#344)", {
  out <- function(crit, delta)
    c(paste(' * convergence criterion (default=1e-12): ', crit),
      ' * maximum number of iterations (default=10000):           9',
      ' In round           9 convergence=  2.260000000000000E-015',
      paste('  delta convergence= ', delta))
  expect_false(reml_stopped_at_cap(out('8.7700000E-26', '8.630000000000000E-015'), 9, 2.26e-15))
  expect_true(reml_stopped_at_cap(out('8.7700000E-26', '8.630000000000000E-012'), 9, 2.26e-15))
  ## under BLUPF90+'s own criterion a run is read as before
  expect_true(reml_stopped_at_cap(out('1.0000000E-12', '3.000000000000000E-007'), 9, 2e-9))
})
