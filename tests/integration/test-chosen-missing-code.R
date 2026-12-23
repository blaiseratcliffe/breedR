### The code that breedR chooses for missing responses (#333) ###
context("The code that breedR chooses for missing responses (#333)")

## 3 blocks of globulus: 208 records, all observed. The centred response is
## between -8.7 and 8.6
d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))
i <- c(3L, 7L, 11L, 15L, 20L, 25L)
centred <- function(divisor, value, rows = i) {
  d$phe_X <- round((d$phe_X - mean(d$phe_X)) / divisor, 6)
  d$phe_X[rows] <- value
  d
}
## EM, since AI-REML stops at once for variances as small as some of these
fit_gl <- function(data, opt = NULL)
  suppressMessages(remlf90(phe_X ~ gg, random = ~ bl, data = data,
                           method = 'em', progsf90.options = opt))

## What the backend prints: its code, and the records without observation
echo <- function(fit)
  as.numeric(sub('.*:', '', grep('missing observation (default=0):',
                                 fit$reml$output, fixed = TRUE, value = TRUE)))
listed_missing <- function(fit) {
  x <- grep('All traits are missing.*line=', fit$reml$output, value = TRUE)
  sort(as.integer(sub('.*line= *', '', x)))
}
missing_rows <- function(fit) which(is.na(unname(residuals(fit))))
## The variances on the scale of the response without divisor, since for
## numbers below the tolerance expect_equal() compares absolute differences
variances <- function(fit, divisor) as.matrix(fit$var)[, 1] * divisor^2

test_that("NA in a small response is not fitted (#333)", {
  expect_identical(nrow(d), 208L)
  ## the variances of the response without scaling
  ref <- variances(fit_gl(centred(1, NA)), 1)
  for (k in c(200, 2000)) {
    fit <- fit_gl(centred(k, NA))
    expect_equal(echo(fit), -9)
    expect_identical(listed_missing(fit), i)
    expect_identical(missing_rows(fit), i)
    expect_equal(variances(fit, k), ref, tolerance = 1e-3)
    ## the fit without those records
    expect_equal(variances(fit, k),
                 variances(fit_gl(centred(k, NA)[-i, ]), k), tolerance = 1e-3)
  }
})

test_that("responses of 0 in a small response are fitted (#333)", {
  for (k in c(200, 2000)) {
    fit <- fit_gl(centred(k, 0))
    expect_identical(listed_missing(fit), integer(0))
    expect_identical(missing_rows(fit), integer(0))
    expect_identical(nobs(fit), 208L)
    ## the same with a value next to 0
    ref <- fit_gl(centred(k, 1e-12))
    expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)))
    expect_equal(variances(fit, k), variances(ref, k), tolerance = 1e-4)
  }
})

test_that("NA and 0 are told apart in a small response (#333)", {
  for (k in c(200, 2000)) {
    fit <- fit_gl(centred(k, rep(c(NA, 0), each = 3)))
    expect_identical(listed_missing(fit), i[1:3])
    expect_identical(nobs(fit), 205L)
    ref <- fit_gl(centred(k, rep(c(NA, 1e-12), each = 3)), 'missing -99')
    expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)))
    expect_equal(variances(fit, k), variances(ref, k), tolerance = 1e-4)
  }
})

test_that("gibbsf90() leaves out NA in a small response (#333)", {
  fit <- suppressMessages(
    gibbsf90(phe_X ~ gg, random = ~ bl, data = centred(2000, NA),
             var.ini = list(bl = 3e-7, residuals = 2.5e-6), n_samples = 200,
             burnin = 20, thin = 10, seed = c(11, 22)))
  expect_true(any(grepl('Missing traits found in +6 +records', fit$output)))
})

test_that("the largest code is read, and larger responses stop (#333)", {
  ## Two rounds: whether fits of this size converge does not matter here
  big <- function(largest, shift = 0) {
    y <- d$phe_X - mean(d$phe_X)
    d$phe_X <- round(y / max(abs(y)) * 9e7) + shift
    d$phe_X[1] <- largest
    d$phe_X[i] <- NA
    suppressWarnings(fit_gl(d, 'maxrounds 2'))
  }
  fit <- big(-1e8)
  expect_equal(echo(fit), -999999999)
  expect_identical(listed_missing(fit), i)
  expect_error(big(-1e8 - 1), 'Rescale the response')
  ## of one sign: the default code
  fit <- big(2e8, shift = 2e8)
  expect_length(echo(fit), 0)
  expect_identical(listed_missing(fit), i)
})
