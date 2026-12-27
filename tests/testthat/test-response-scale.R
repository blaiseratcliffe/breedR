### Response of small or large scale (#344) ###
context("Response of small or large scale (#344)")

## BLUPF90+ 2.73 holds quantities in the units of the variances against fixed
## limits. An AI-REML run ends when the mean absolute step of the variances is below
## sqrt(conv_crit) = 1e-6: a relative step of 1e-7 for a variance of 10. It also ends
## when the squared steps of the random effects' variances, summed over the traits, are
## below conv_crit times their squares. A pivot of the AI matrix, of the order of
## 1/variance^2, is 0 below tol = 1e-12. The expected values are those rules written
## out for each variance, not the code's own; the steps may be 100 times those, or some
## fits on a bound end at wrong variances. They are compared as ratios to 1:
## expect_equal() takes the difference itself for an expected value below the tolerance.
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
  for (v in c(0.0101, 1, 12, 9.9e4)) {
    expect_identical(one(v)$options, plain)
    expect_length(one(v)$warnings, 0L)
  }
})

test_that("the options are passed up to the ends of the range, and beyond them it is warned (#344)", {
  for (v in c(1.01e-7, 9.9e-3, 1.01e5, 9.9e6)) {
    x <- one(v)
    expect_length(value(x, 'tol'), 1L)
    expect_length(x$warnings, 0L)
  }
  for (v in c(9.9e-8, 1.01e7)) {
    x <- one(v)
    expect_identical(x$options, plain)
    expect_length(x$warnings, 1L)
  }
})

test_that("the step that ends an AI-REML run follows a small response", {
  for (v in c(1e-6, 1e-4, 5e-3)) {
    crit <- value(one(v), 'conv_crit')
    expect_length(crit, 1L)
    expect_equal(sqrt(crit) / (1e-5 * v), 1, tolerance = 1e-2)
  }
})

## Traits less than 100 times apart are all small or all large: the step is that of the
## smallest, and the pivots are those of the smallest or of the largest. EM-REML gets
## the pivots of both at once: 1e-12 times v/10 for a variance v under 10, and times
## (10/V)^2 for one V over it.
pair_tol <- function(v, w) 1e-12 * min(1, v / 10, w / 10) * min(1, (10 / max(v, w))^2)

test_that("traits within a factor of 100 get the limits of the smallest or of the largest (#344)", {
  for (v in list(c(1.1e-6, 1e-4), c(9e-3, 1e-4), c(9.9e-3, .98), c(2e-7, 1.9e-5))) {
    x <- two(v[1], v[2])
    expect_equal(sqrt(value(x, 'conv_crit')) / (1e-5 * min(v)), 1, tolerance = 1e-2)
    for (o in c('tol', 'set_eig')) expect_equal(value(x, o) / (1e-13 * min(v)), 1, tolerance = 1e-2)
    expect_length(x$warnings, 0L)
  }
  ## BLUPF90+'s own conv_crit
  for (v in list(c(5e6, 5e6), c(5.8e4, 1.4e5), c(2e5, 9e6), c(1.05e5, 1.1e3))) {
    x <- two(v[1], v[2])
    expect_length(value(x, 'conv_crit'), 0L)
    for (o in c('tol', 'set_eig')) expect_equal(value(x, o) / (1e-10 / max(v)^2), 1, tolerance = 1e-2)
    expect_length(x$warnings, 0L)
  }
})

test_that("traits between 0.01 and 1e5 are left alone however far apart (#344)", {
  for (v in list(c(.0101, 9.9e4), c(1, 5e4), c(9e4, .02))) {
    x <- two(v[1], v[2])
    expect_identical(x$options, plain)
    expect_length(x$warnings, 0L)
  }
})

test_that("the pivots taken as zero follow a large response", {
  for (v in c(2e5, 5e6)) {
    for (o in c('tol', 'set_eig'))
      expect_equal(value(one(v), o) * v^2 / (1e-12 * 10^2), 1, tolerance = 1e-2)
    expect_length(value(one(v), 'conv_crit'), 0L)
  }
  ## one trait over 1e5 is enough
  expect_equal(value(two(5e6, 6e4), 'tol') * 5e6^2 / (1e-12 * 10^2), 1, tolerance = 1e-2)
})

## Beyond a factor of 100 the options were found to do harm where a variance is 0: the
## fit is that of BLUPF90+'s own limits, and each trait is named that is to be rescaled.
## A variance of 10^0.5 to 10^2.5, 3.2 to 316, is left: near 0.1 to 1 those limits still
## get some fits on a bound wrong.
left <- function(v) v > 10^.5 * (1 - 1e-9) & v < 10^2.5 * (1 + 1e-9)
factors <- function(msg) {
  m <- regmatches(msg, gregexpr("multiply ('[^']+'|the response|trait [0-9]+) by [0-9.e+-]+", msg))[[1]]
  stats::setNames(as.numeric(sub('^.* by ', '', sub('[.]$', '', sub(', *$', '', m)))), sub('^multiply (.*) by .*$', '\\1', m))
}

test_that("traits more than 100 times apart, one out of the range, are fitted as they were and warned of (#344)", {
  cases <- list(list(c(7.2e-4, 2.2e5), c("'a'" = 100, "'b'" = .01)), list(c(2.2e5, 7.2e-4), c("'a'" = .01, "'b'" = 100)),
                ## the second is in the plain range, but 4500 times the first rescaled
                list(c(2e-3, 9e4), c("'a'" = 100, "'b'" = .01)), list(c(9e-3, .95), c("'a'" = 100, "'b'" = 10)),
                ## one of the two needs no factor
                list(c(1.5e-6, 12), c("'a'" = 1e4)), list(c(30, 9e5), c("'b'" = .01)), list(c(1.05e5, 9), c("'a'" = .01)),
                ## just over the factor
                list(c(9e6, 8.8e4), c("'a'" = .001, "'b'" = .01)))
  for (z in cases) {
    v <- z[[1]]
    x <- two(v[1], v[2])
    expect_identical(x$options, plain)
    expect_length(x$warnings, 1L)
    by <- factors(x$warnings)
    expect_equal(by, z[[2]])
    ## as the warning says
    k <- c("'a'" = 1, "'b'" = 1); k[names(by)] <- by
    w <- v * k^2
    expect_true(all(left(w)))
    y <- two(w[1], w[2])
    expect_identical(y$options, plain)
    expect_length(y$warnings, 0L)
  }
  ## it does not say that the factor alone is the trouble
  expect_match(two(7.2e-4, 2.2e5)$warnings, fixed = TRUE,
               "relied on for a trait with a variance outside 0.01 to 1e+05 beside one with a variance more than 100 times larger or smaller: the fit")
  expect_match(two(7.2e-4, 2.2e5)$warnings, "The variance of 'a' is 0.00072: multiply 'a' by 100. The variance of 'b' is 220000: multiply 'b' by 0.01, and",
               fixed = TRUE)
})

test_that("the factors of the warning bring any traits together, into the plain range (#344)", {
  for (lo in 10^seq(-11, 6, .37)) for (r in c(101, 3e3, 2.7e5, 8e8)) {
    v <- c(a = lo, b = lo * r)
    if (min(v) >= 1e-2 && max(v) <= 1e5) next
    msg <- NULL
    withCallingHandlers(warn_response_scale(v, 'ai'), breedR_response_scale = function(w) {
      msg <<- conditionMessage(w); invokeRestart('muffleWarning') })
    k <- c("'a'" = 1, "'b'" = 1); by <- factors(msg); k[names(by)] <- by
    expect_true(all(left(v * k^2)))
    expect_false(any(by == 1))
  }
})

test_that("the factor leaves a variance of 3.2 to 316, up to its ends (#344)", {
  expect_equal(scale_factor(c(3.17, 316, 3.15, 317, .0317, 3.16e4, .0315, 3.17e4)), c(1, 1, 10, .1, 10, .1, 100, .01))
  expect_equal(scale_factor(c(.003, 1e-4, 4e8, .1, 1, 10, 100)), c(100, 1000, 1e-4, 10, 10, 1, 1))
  v <- 10^seq(-12, 12, .0137)
  expect_true(all(left(v * scale_factor(v)^2)))
  ## the factors are powers of 10
  expect_equal(log10(scale_factor(v)), round(log10(scale_factor(v))))
})

test_that("EM-REML passes the pivots' limits for a large trait whatever the small one is (#344)", {
  em <- c(plain, 'EM-REML')
  expect_identical(two(1e-4, 12, method = 'em')$options, em)
  for (v in list(c(1e-4, 9e5), c(1e-6, 5e6), c(1e-8, 3e6), c(3e6, 1e-8))) {
    x <- two(v[1], v[2], method = 'em')
    expect_equal(value(x, 'tol') / pair_tol(v[1], v[2]), 1, tolerance = 1e-2)
    expect_length(value(x, 'conv_crit'), 0L)
    expect_length(x$warnings, 0L)
  }
})

test_that("an option in a string of several lines is the user's, and one BLUPF90+ does not read is not (#344)", {
  x <- one(1e-5, progsf90.options = 'maxrounds 50\nOPTION conv_crit 1e-10')
  expect_length(grep('^conv_crit', x$options), 0L)
  expect_length(value(x, 'tol'), 1L)
  for (o in c('conv_crit\t1e-10', 'conv_crit=1e-10'))
    expect_length(grep('^conv_crit ', one(1e-5, progsf90.options = o)$options), 1L)
})

test_that("EM-REML gets the limits of the pivots only, and only for a large response", {
  em <- c(plain, 'EM-REML')
  expect_identical(one(1e-5, method = 'em')$options, em)
  expect_identical(one(5e6, method = 'em')$options[1:3], em)
  expect_equal(value(one(5e6, method = 'em'), 'tol') * 5e6^2 / 1e-10, 1, tolerance = 1e-2)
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
  expect_equal(sqrt(value(x, 'conv_crit')) / (1e-5 * 1e-4), 1, tolerance = .1)
})

test_that("beyond the range where that was found to be enough, remlf90() warns and names the factor", {
  x <- one(4e8)
  expect_identical(x$options, plain)
  expect_length(x$warnings, 1L)
  expect_match(x$warnings, 'variance of the response is 4e+08: multiply the response by 1e-04', fixed = TRUE)
  expect_match(one(4e-10)$warnings, 'multiply the response by 1e+05', fixed = TRUE)
  expect_match(two(4e7, 4e8)$warnings, "outside 1e-07 to 1e+07: the fit can be wrong and look like any other. The variance of 'a' is 4e+07: multiply 'a' by 0.001. The variance of 'b' is 4e+08: multiply 'b' by 1e-04, and", fixed = TRUE)
  ## EM-REML gives the variances of a small response
  expect_length(one(4e-10, method = 'em')$warnings, 0L)
  ## and of a trait of 0.5 beside a large one: only the large one is named
  x <- two(4e7, .5, method = 'em')
  expect_length(x$warnings, 1L)
  expect_identical(factors(x$warnings), c("'a'" = .001))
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

## The variance components can be further apart than the variances of the traits. The
## program is replaced by one that prints the (co)variances `est`, the residual last,
## as BLUPF90+ 2.73 does, for two traits 'a' and 'b' of variances v. The run ends
## `end`: with the AI matrix 'bent' in its last round, near a bound; at its 'limit' of
## rounds; at the round of the limit, but having 'met' its criterion; or otherwise.
reml_print <- function(est, logl = 100, ai = TRUE, end = '') {
  block <- function(x) apply(x, 1, function(r) paste0('  ', paste(sprintf('%.5E', r), collapse = '  ')))
  c(' * convergence criterion (default=1e-12):  1.0000000E-16',
    paste(' * maximum number of iterations (default=10000):', if (end %in% c('limit', 'met')) 5 else 1000),
    ' Number of Traits                2', paste('-2logL =', logl, ': AIC =', logl + 8),
    if (end == 'bent') 'Corrections made:    1 , final bending proportions of AI and EM     0.990000    0.010000',
    paste(' In round  5  convergence= ', if (end %in% c('limit', 'bent')) '1.0E-013' else '1.0E-017'), '  delta convergence=  1.0E-007',
    unlist(lapply(seq_along(est), function(i)
      c(if (i < length(est)) paste(' Genetic variance(s) for effect ', i + 1) else ' Residual variance(s)', block(est[[i]])))),
    if (ai) c(' inverse of AI matrix (Sampling Variance)', block(diag(3 * length(est))), ' Correlations from inverse of AI matrix',
              block(diag(3 * length(est))),
              unlist(lapply(seq_along(est), function(i) c(if (i < length(est)) ' SE for G' else ' SE for R', block(abs(est[[i]]) + 1))))),
    ' *** Statistical Method: VCE')
}
## The messages of the scale warnings of a fit; `prints` gives the output of each run
fit_warnings <- function(prints, v, ..., call = quote(remlf90(cbind(a, b) ~ 1, random = ~ g, data = d, ...))) {
  d <- data.frame(expand.grid(r = 1:8, c = 1:5), a = resp(v[1]), b = rev(resp(v[2])), g = gl(8, 5))
  runs <- 0L
  local_mocked_bindings(check_progsf90 = function(...) TRUE, .package = 'breedR')
  local_mocked_bindings(system2 = function(...) {
    runs <<- runs + 1L
    writeLines(c('trait/effect level  solution  s.e.', paste(1:2, rep(1:2, c(2, 16)), rep(c(1, 1:8), each = 2), .5, .1)), 'solutions')
    prints[[min(runs, length(prints))]]
  }, .package = 'base')
  msgs <- character(0)
  withCallingHandlers(suppressMessages(eval(call)), warning = function(w) {
    if (inherits(w, 'breedR_response_scale')) msgs <<- c(msgs, conditionMessage(w))
    invokeRestart('muffleWarning') })
  msgs
}
G2 <- function(x, y, r = 0) matrix(c(x, r * sqrt(x * y), r * sqrt(x * y), y), 2)
far <- 'a fit whose largest variance component is more than 2e+07 times its smallest residual variance'
doubt <- c(bent = 'The AI-REML run ended near a bound of the parameter space (a variance at 0, or a correlation at 1 or -1), and a trait has a variance below 0.01.',
           limit = 'The AI-REML run stopped at its limit of rounds, and a trait has a variance below 0.01.')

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
  run <- function(v1, v2, ..., out = NULL) {
    ## 0 is the code for missing without an option
    y <- cbind(resp(v1), rev(resp(v2))); y[5, 1] <- 0
    writeLines(par, file.path(dir, 'renf90.par'))
    writeLines(paste(format(y[, 1], digits = 12), format(y[, 2], digits = 12), 1, rep(1:8, each = 5)),
               file.path(dir, 'renf90.dat'))
    rn <- c(parse_renumf90(dir), list(dir = dir)); seen <- NULL
    local_mocked_bindings(system2 = function(command, ..., input = NULL) {
      seen <<- readLines(input)
      c(' Read 40 records in .28 s,  9 nonzeroes', ' In round 1', out) }, .package = 'base')
    msgs <- character(0)
    withCallingHandlers(remlf90_from_renum(rn, ...), breedR_response_scale = function(w) {
      msgs <<- c(msgs, conditionMessage(w)); invokeRestart('muffleWarning') })
    list(options = sub('^OPTION ', '', grep('^OPTION', seen, value = TRUE)), warnings = msgs)
  }
  expect_identical(run(12, 3)$options, plain)
  x <- run(1e-4, 1e-5)
  expect_equal(sqrt(value(x, 'conv_crit')) / (1e-5 * 1e-5), 1, tolerance = .1)
  x <- run(7.2e-4, 2.2e5)
  expect_identical(x$options, plain)
  expect_length(x$warnings, 1L)
  expect_match(x$warnings, 'multiply trait 1 by 100. The variance of trait 2', fixed = TRUE)
  expect_equal(value(run(6e4, 5e6), 'tol') * 5e6^2 / 1e-10, 1, tolerance = 1e-2)
  expect_match(run(12, 4e8)$warnings, 'variance of trait 2 is 4e+08: multiply trait 2 by 1e-04', fixed = TRUE)
  expect_identical(run(1e-4, 1e-5, progsf90.options = c('conv_crit 1d-9', 'tol 1d-9', 'set_eig 1d-9'))$options,
                   c(plain, 'conv_crit 1d-9', 'tol 1d-9', 'set_eig 1d-9'))
  ## the warning after the fit, once
  out <- reml_print(list(G2(6e-4, 3e4), G2(1.4e-3, 6e4)))
  x <- run(.02, 9e4, out = out)
  expect_identical(x$options, plain)
  expect_length(x$warnings, 1L)
  expect_match(x$warnings, far, fixed = TRUE)
  expect_identical(factors(x$warnings), c('trait 1' = 100, 'trait 2' = .01))
  expect_length(run(.02, 9e4, out = out, method = 'em')$warnings, 0L)
  ## a small trait in a run that ended near a bound or at its limit
  out <- function(end) reml_print(list(G2(3e-4, .02), G2(7e-4, .07)), end = end)
  for (end in c('bent', 'limit')) {
    w <- run(8e-4, .07, out = out(end))$warnings
    expect_length(w, 1L)
    expect_match(w, doubt[[end]], fixed = TRUE)
    expect_identical(factors(w), c('trait 1' = 100, 'trait 2' = 10))
    expect_length(run(8e-4, .07, out = out(end), method = 'em')$warnings, 0L)
  }
  expect_length(run(8e-4, .07, out = out(''))$warnings, 0L)
  ## not beside the warning before the fit
  expect_length(run(7.2e-4, 2.2e5, out = out('bent'))$warnings, 1L)
  ## an output without readable variances
  expect_length(run(.02, 9e4, out = c(' Residual variance(s)', '  NaN  NaN', '  NaN  NaN'))$warnings, 0L)
})

test_that("components further apart than the variances of the traits are warned of after the fit (#344)", {
  ## 90 % of the variance of 'a' is explained by the fixed effects
  w <- fit_warnings(list(reml_print(list(G2(6e-4, 3e4), G2(1.4e-3, 6e4)))), c(.02, 9e4))
  expect_length(w, 1L)
  expect_match(w, far, fixed = TRUE)
  expect_match(w, "The variance of 'a' is 0.02: multiply 'a' by 100. The variance of 'b' is 90000: multiply 'b' by 0.01, and fit the model again.",
               fixed = TRUE)
  ## the largest component can be of another term than the residual, and the order of the traits does not matter
  expect_length(fit_warnings(list(reml_print(list(G2(9e4, 2e-4), G2(1e3, 2e-3)))), c(9e4, .02)), 1L)
  ## a residual variance of 0
  expect_length(fit_warnings(list(reml_print(list(G2(3e-5, 9e3), G2(0, 2.1e4)))), c(.02, 3e4)), 1L)
  ## the largest component 2.1e7 and 1.9e7 times the smallest residual variance
  expect_length(fit_warnings(list(reml_print(list(G2(6e-4, 3e4), G2(2.86e-3, 6e4)))), c(.02, 9e4)), 1L)
  expect_length(fit_warnings(list(reml_print(list(G2(6e-4, 3e4), G2(3.16e-3, 6e4)))), c(.02, 9e4)), 0L)
  ## a small variance of another term does no harm
  expect_length(fit_warnings(list(reml_print(list(G2(2e-8, 3e4), G2(1.4e-2, 6e4)))), c(.02, 9e4)), 0L)
})

test_that("the warning after the fit is not given where the units are not the cause, or are named already (#344)", {
  ## a residual variance going to 0 in traits of about equal units
  void <- list(reml_print(list(G2(8, 5), G2(0, 7))))
  near <- list(reml_print(list(G2(8, 5), G2(1e-9, 7))))
  for (v in list(c(10, 12), c(9, 14), c(12, 10), c(.09, .11), c(10, 900)))
    for (x in list(void, near)) expect_length(fit_warnings(x, v), 0L)
  ## the trait whose residual variance goes to 0 has the largest component too
  expect_length(fit_warnings(list(reml_print(list(G2(8, 9e3), G2(3, 1e-6)))), c(10, 9e3)), 0L)
  ## the two components are of different traits, which rescaling can bring together from
  ## a factor of 100 on; the trait that needs no factor is not named
  expect_length(fit_warnings(list(reml_print(list(G2(.4, 20), G2(1e-6, 60)))), c(1, 90)), 0L)
  w <- fit_warnings(list(reml_print(list(G2(.4, 20), G2(1e-6, 60)))), c(1, 110))
  expect_identical(factors(w), c("'a'" = 10))
  ## warned before the fit
  w <- fit_warnings(list(reml_print(list(G2(3e-5, 1e5), G2(7e-5, 1e5)))), c(7.2e-4, 2.2e5))
  expect_length(w, 1L)
  expect_match(w, 'a trait with a variance outside', fixed = TRUE)
  ## EM-REML
  expect_length(fit_warnings(list(reml_print(list(G2(6e-4, 3e4), G2(1.4e-3, 6e4)), ai = FALSE)), c(.02, 9e4), method = 'em'), 0L)
})

## Within a factor of 100 most fits of small traits are right, also near a bound: only
## the end of the run tells of those that can be wrong
test_that("a small trait is named after a fit that ended near a bound or at its limit of rounds (#344)", {
  fit <- function(v, end, ...) fit_warnings(list(reml_print(list(G2(.3 * v[1], .3 * v[2]), G2(.7 * v[1], .7 * v[2])), end = end, ...)), v)
  for (end in c('bent', 'limit')) {
    ## the traits that the factors change, whatever the order
    for (z in list(list(c(8e-4, .07), c("'a'" = 100, "'b'" = 10)), list(c(.0045, 5e-5), c("'a'" = 100, "'b'" = 1000)),
                   list(c(5e-5, 5e-5), c("'a'" = 1000, "'b'" = 1000)), list(c(.5, 9.9e-3), c("'a'" = 10, "'b'" = 100)))) {
      w <- fit(z[[1]], end)
      expect_length(w, 1L)
      expect_match(w, doubt[[end]], fixed = TRUE)
      expect_identical(factors(w), z[[2]])
    }
    ## all traits of 0.01 or more, and large ones
    for (v in list(c(.0101, .5), c(.0101, .0101), c(12, 3), c(2e5, 9e6), c(9e6, 9e6))) expect_length(fit(v, end), 0L)
    ## warned before the fit: too far apart, and too small
    for (v in list(c(7.2e-4, 2.2e5), c(5e-8, 2e-6))) {
      w <- fit(v, end)
      expect_length(w, 1L)
      expect_match(w, 'cannot be relied on for', fixed = TRUE)
    }
    ## one trait, and EM-REML
    out <- reml_print(list(G2(3e-4, 3e-4), G2(7e-4, 7e-4)), end = end)
    expect_warning(warn_fit_scale(out, c(a = 8e-4, b = 8e-4), 'ai'), doubt[[end]], fixed = TRUE)
    expect_warning(warn_fit_scale(out, c(a = 8e-4), 'ai'), NA)
    expect_warning(warn_fit_scale(out, c(a = 8e-4, b = 8e-4), 'em'), NA)
  }
  ## a trait of variance 0, or whose variance is not known: no factor for it
  for (v in list(c(0, 8e-4), c(8e-4, 0), c(NA, 8e-4)))
    expect_warning(warn_fit_scale(reml_print(list(G2(3e-4, 3e-4), G2(7e-4, 7e-4)), end = 'bent'), v, 'ai'), NA)
  ## runs that ended otherwise
  for (end in c('', 'met')) for (v in list(c(8e-4, .07), c(5e-5, 5e-5))) expect_length(fit(v, end), 0L)
})

test_that("the advice after such a fit agrees with the other warning of it (#344)", {
  said <- function(end) {
    w <- character(0)
    withCallingHandlers(warn_fit_scale(reml_print(list(G2(3e-4, .02), G2(7e-4, .07)), end = end), c(a = 8e-4, b = .07), 'ai'),
                        warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart('muffleWarning') })
    w
  }
  advice <- paste(" The units of a trait this small can be the cause, and the fit wrong. The variance of 'a' is 8e-04: multiply 'a' by 100.",
                  "The variance of 'b' is 0.07: multiply 'b' by 10, and fit the model again")
  expect_identical(said('limit'), paste0(doubt[['limit']], advice, '.'))
  ## the warning of a bound says to read the matrix as on it: not before this
  expect_identical(said('bent'), paste0(doubt[['bent']], advice, ' before you read this fit as on that bound.'))
})

test_that("an AR grid warns once, of the fit it returns (#344)", {
  grid <- quote(remlf90(cbind(a, b) ~ 1, data = d, spatial = list(model = 'AR', coordinates = d[, c('r', 'c')],
                                                                    rho = rbind(c(.3, .3), c(.8, .8), c(.5, .5)))))
  ok <- list(G2(4e-3, 3e4), G2(1.4e-2, 6e4)); wide <- list(G2(6e-4, 3e4), G2(1.4e-3, 6e4))
  expect_length(fit_warnings(list(reml_print(wide, 50), reml_print(wide, 40), reml_print(wide, 60)), c(.02, 9e4), call = grid), 1L)
  ## of a fit that is not returned nothing is said
  expect_length(fit_warnings(list(reml_print(wide, 50), reml_print(ok, 40), reml_print(wide, 60)), c(.02, 9e4), call = grid), 0L)
  small <- list(G2(3e-4, .02), G2(7e-4, .07))
  bent <- function(logl) reml_print(small, logl, end = 'bent')
  expect_length(fit_warnings(list(bent(50), bent(40), bent(60)), c(8e-4, .07), call = grid), 1L)
  expect_length(fit_warnings(list(bent(50), reml_print(small, 40), bent(60)), c(8e-4, .07), call = grid), 0L)
})

## remlf90_from_renum() runs on files that breedR did not always write. `lines` is
## renf90.dat, NULL for a file that is not there, and `opts` are lines added to
## the parameter file. The program is replaced; what it gets, what is warned of
## and the error are returned.
renum_run <- function(lines, opts = NULL, ..., md5 = TRUE, column = 1, read = 40, datafile = 'renf90.dat') {
  par <- c('DATAFILE', paste0(' ', datafile), 'NUMBER_OF_TRAITS', '           1', 'NUMBER_OF_EFFECTS',
           '           1', 'OBSERVATION(S)', paste0('    ', column), 'WEIGHT(S)', ' ',
           'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]',
           ' 2         1 cross ', 'RANDOM_RESIDUAL VALUES', '   1', opts)
  dir <- breedR_workdir('renum_344_'); bin <- breedR_workdir('bin_344_')
  file.create(file.path(bin, progsf90_files(breedR.os.type())))
  old <- breedR.getOption('breedR.bin'); breedR.setOption('breedR.bin', bin)
  on.exit({ breedR.setOption('breedR.bin', old); unlink(c(dir, bin), recursive = TRUE) })
  writeLines(par, file.path(dir, 'renf90.par'))
  if (!is.null(lines)) writeLines(lines, file.path(dir, datafile), useBytes = TRUE)
  ## the records are counted in renf90.dat
  if (datafile != 'renf90.dat') writeLines(records(12), file.path(dir, 'renf90.dat'))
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
  small <- function(x) expect_equal(sqrt(value(x, 'conv_crit')) / (1e-5 * 1e-4), 1, tolerance = .1)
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

test_that("an option in the parameter file of RENUMF90 is the user's (#344)", {
  x <- renum_run(records(1e-4), opts = 'OPTION conv_crit 1e-10')
  expect_identical(grep('^conv_crit', x$options, value = TRUE), 'conv_crit 1e-10')
  expect_length(value(x, 'tol'), 1L)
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

test_that("remlf90_from_renum() takes the variance from the data file the parameter file names (#344)", {
  x <- renum_run(records(1e-4), datafile = 'other.dat')
  expect_equal(sqrt(value(x, 'conv_crit')) / (1e-5 * 1e-4), 1, tolerance = .1)
})
