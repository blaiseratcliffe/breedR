### Responses equal to the code the backend takes as missing (#262) ###
context("Responses equal to the backend's code for missing (#262)")

## The logs of the issue #40 fixtures (BLUPF90+ 2.73, see
## inst/testdata/index.json), with the line that BLUPF90+ prints when it takes
## an OPTION missing: y ~ x + random g on 300 records, all observed, and the
## two traits y and y2 in the EM one. The codes are written into the data here.
## echo: the code in that line, or NULL for a run that does not print it.
coded_fit <- function(key, fixed, method, var.ini, data, echo) {
  mf <- build.mf(call('remlf90', fixed = fixed, random = ~ g,
                      data = quote(data)))
  effects <- build.effects(mf, NULL, NULL, NULL, var.ini)
  out <- readLines(file.path(testdata, paste0(key, '.log')))
  ## as a fit that converged
  out <- out[!grepl('maximum number of iterations', out, fixed = TRUE)]
  if (!is.null(echo))
    out <- append(out, sprintf(' * missing observation (default=0):%12d', echo),
                  grep('Value of Missing', out))
  fit <- parse_results(file.path(testdata, paste0(key, '.sol')), effects, mf,
                       out, method, quote(remlf90()))
  class(fit) <- c('breedR', 'remlf90')
  fit
}
fit1 <- function(data, echo)
  coded_fit('issue40_capped_ai', y ~ x, 'ai', list(g = 3.4), data, echo)
missing_rows <- function(fit) which(is.na(unname(residuals(fit))))

rows <- c(2L, 50L, 51L, 200L, 300L)
with_y <- function(value) {
  d <- issue40_data()
  d$y[rows] <- value
  d
}

test_that("a coded response is not counted and has no residual (#262)", {
  d <- issue40_data()
  expect_identical(nrow(d), 300L)
  expect_false(anyNA(d$y) || any(d$y %in% c(0, -99)))
  fit <- fit1(with_y(-99), -99L)
  ref <- fit1(with_y(NA), -99L)

  ## 300 records less 5 coded; an intercept and a covariate
  expect_identical(nobs(fit), 295L)
  expect_identical(attributes(logLik(fit))[c('nall', 'nobs')],
                   list(nall = 295L, nobs = 293L))
  ## two variances
  expect_equal(BIC(fit), fit$fit[['-2logL']] + log(293) * 2)
  expect_identical(missing_rows(fit), rows)
  expect_identical(residuals(fit), residuals(ref))
  expect_equal(model.frame(fit), model.frame(ref))
  ## a coded record keeps its fitted value
  expect_identical(fitted(fit), fitted(ref))
  expect_false(anyNA(fitted(fit)))
})

test_that("the code is the one the backend says it used (#262)", {
  ## given 'missing -99.9' it prints and uses -99
  expect_identical(nobs(fit1(with_y(-99.9), -99L)), 300L)
  ## of two options it prints and uses the first: 2 responses of -99
  expect_identical(missing_rows(fit1(with_y(c(-99, -99, -88, -88, -88)), -99L)),
                   rows[1:2])
  ## the default, 0, holds unless it prints another
  expect_identical(nobs(fit1(with_y(-99), NULL)), 300L)
  expect_identical(nobs(fit1(with_y(0), -99L)), 300L)
})

test_that("without any option the fit agrees with the records used (#262)", {
  ## A response on both sides of 0 and within 0.1 of it gets no OPTION missing,
  ## and the backend leaves out the responses of exactly 0. Whether it should is
  ## not tested here: only that the fit counts the records that were used.
  d <- issue40_data()
  d$y <- (d$y - mean(d$y)) / 200
  expect_true(min(d$y) < 0 && max(d$y) > 0.01 && max(abs(d$y)) < 0.1)
  expect_false(any(d$y == 0))
  expect_identical(pf90_code_missing(d$y), 0)
  expect_identical(nobs(fit1(d, NULL)), 300L)
  d$y[rows] <- 0
  fit <- fit1(d, NULL)
  expect_identical(nobs(fit), 295L)
  expect_identical(missing_rows(fit), rows)
})

test_that("equality with the code is that of the backend (#262)", {
  ## As found by BLUPF90+ 2.73: single precision, and numbers too small for a
  ## normal one are 0 (the integration tests have the same values).
  is_coded <- function(value, echo) is.na(fit1(with_y(value), echo)$mf$y[rows])
  expect_identical(
    is_coded(-99 - c(1e-7, 3.8e-6, 2^-18, 5e-6, 1e-5), -99L),
    c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(
    is_coded(-99 + c(1e-7, 3.8e-6, 2^-18, 5e-6, 1e-5), -99L),
    c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(
    is_coded(c(1e-300, 1e-39, -1e-39, 1.2e-38, 1e-10), 0L),
    c(TRUE, TRUE, TRUE, FALSE, FALSE))
})

test_that("each trait has its own coded responses (#262)", {
  d <- issue40_data()
  expect_false(anyNA(d[c('y', 'y2')]))
  d$y[1:4] <- -99                      # leaves 296 values of y
  d$y2[c(4, 10)] <- -99                # leaves 298 of y2
  fit <- coded_fit('issue40_capped_em_mt', cbind(y, y2) ~ x, 'em',
                   list(g = matrix(c(3.4, .92, .92, .76), 2)), d, -99L)
  expect_identical(nobs(fit), 594L)
  ## an intercept and a covariate in each trait
  expect_identical(attr(logLik(fit), 'nobs'), 590L)
  res <- unname(residuals(fit))
  expect_identical(which(is.na(res[, 1])), 1:4)
  expect_identical(which(is.na(res[, 2])), c(4L, 10L))
})

test_that("a fit without coded responses keeps its data and counts (#262)", {
  d <- issue40_data()
  d$y[7] <- NA
  for (echo in list(NULL, -99L)) {
    fit <- fit1(d, echo)
    expect_identical(nobs(fit), 299L)
    expect_identical(model.frame(fit)$y, d$y)
    expect_identical(unname(residuals(fit)), unname(d$y - fitted(fit)))
  }
})
