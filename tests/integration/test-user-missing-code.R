### Responses equal to the code the backend takes as missing (#262) ###
context("Responses equal to the backend's code for missing (#262)")

## 3 blocks of globulus: 208 records, all observed, and 14 levels of gg, also
## without the records i
d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))
i <- c(3L, 7L, 11L, 15L)
coded <- function(value, rows = i) {
  d$phe_X[rows] <- value
  d
}
fit_gl <- function(data, opt = NULL, ...)
  suppressMessages(remlf90(phe_X ~ gg, random = ~ bl, data = data,
                           var.ini = list(bl = 1, residuals = 10),
                           progsf90.options = opt, ...))

## The records without any observation, as the backend lists them
listed_missing <- function(fit) {
  x <- grep('All traits are missing.*line=', fit$reml$output, value = TRUE)
  sort(as.integer(sub('.*line= *', '', x)))
}
missing_rows <- function(fit) which(is.na(unname(residuals(fit))))

test_that("a coded response is as one that is NA (#262)", {
  expect_identical(nrow(d), 208L)
  expect_false(anyNA(d$phe_X))
  expect_identical(nlevels(d$gg), 14L)
  expect_identical(nlevels(droplevels(d$gg[-i])), 14L)
  ref <- fit_gl(coded(NA))
  for (opt in list('missing -99',
                   c('maxrounds 100', '  missing  -9.9d1', 'conv_crit 1d-12'),
                   c('missing -99', 'missing -88'))) {
    fit <- fit_gl(coded(-99), opt)
    expect_identical(listed_missing(fit), i)
    expect_identical(missing_rows(fit), i)
    ## 208 - 4 records; 14 levels of gg
    expect_identical(nobs(fit), 204L)
    expect_identical(attributes(logLik(fit))[c('nall', 'nobs')],
                     list(nall = 204L, nobs = 190L))
    expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)))
    expect_equal(BIC(fit), BIC(ref))
    expect_equal(residuals(fit), residuals(ref))
    expect_equal(fitted(fit), fitted(ref))
    expect_equal(model.frame(fit), model.frame(ref))
  }
})

test_that("a response the backend uses is counted (#262)", {
  ## it reads the code -99.9 as -99
  fit <- fit_gl(coded(-99.9), 'missing -99.9')
  expect_identical(listed_missing(fit), integer(0))
  expect_identical(nobs(fit), 208L)

  ## It does not know MISSING, and breedR adds an option for its own code,
  ## so -99 is an observation and NA is not
  x <- coded(-99)
  x$phe_X[20] <- NA
  fit <- fit_gl(x, 'MISSING -99')
  expect_true(any(grepl('^OPTION missing -999$',
                        readLines(file.path(fit$reml$dir, 'parameters')))))
  expect_identical(listed_missing(fit), 20L)
  expect_identical(missing_rows(fit), 20L)
  expect_identical(nobs(fit), 207L)

  ## no option
  fit <- fit_gl(d)
  expect_identical(listed_missing(fit), integer(0))
  expect_identical(nobs(fit), 208L)
  expect_identical(unname(model.frame(fit)$phe_X), d$phe_X)
})

test_that("equality with the code is that of the backend (#262)", {
  values <- list(
    'missing -99' = -99 + c(0, 1e-7, 3.8e-6, 2^-18, 5e-6, 1e-5,
                            -1e-7, -3.8e-6, -2^-18, -5e-6, -1e-5),
    'missing 0' = c(0, 1e-300, 1e-39, -1e-39, 1.17549e-38, 1.1755e-38,
                    1.2e-38, 1e-10))
  n_coded <- c(5L, 5L)
  for (k in 1:2) {
    v <- values[[k]]
    ## whether the fit converges does not matter here
    fit <- suppressWarnings(
      fit_gl(coded(v, rows = seq_along(v)), c(names(values)[k], 'maxrounds 2')))
    expect_length(listed_missing(fit), n_coded[k])
    expect_identical(which(is.na(unname(model.frame(fit)$phe_X))),
                     listed_missing(fit))
  }
})

test_that("without a user's code the fit agrees with the records used (#262)", {
  ## For a response on both sides of 0 and within 0.1 of it breedR writes the
  ## code -9, and the backend uses the responses of exactly 0 (#333)
  x <- d
  x$phe_X <- round((d$phe_X - mean(d$phe_X)) / 200, 5)
  zero <- c(i, 20L, 25L)
  x$phe_X[zero] <- 0
  expect_true(max(abs(x$phe_X)) < 0.1)
  expect_identical(which(x$phe_X == 0), zero)
  fit <- suppressMessages(remlf90(phe_X ~ gg, random = ~ bl, data = x))
  expect_identical(grep('missing',
                        readLines(file.path(fit$reml$dir, 'parameters')),
                        value = TRUE), 'OPTION missing -9')
  expect_identical(listed_missing(fit), integer(0))
  expect_identical(nobs(fit), 208L)
  ## the records with an observation: 208, less those the backend lists
  used <- setdiff(1:208, listed_missing(fit))
  expect_identical(nobs(fit), length(used))
  expect_identical(which(!is.na(unname(residuals(fit)))), used)
  ## 14 levels of gg
  expect_identical(attr(logLik(fit), 'nobs'), length(used) - 14L)
  expect_equal(BIC(fit), fit$fit[['-2logL']] + 2 * log(length(used) - 14))
})

test_that("each trait has its own coded responses (#262)", {
  x <- d
  set.seed(2)
  x$y2 <- 20 + .5 * x$phe_X + rnorm(208)
  fit_mt <- function(value, opt) {
    x$phe_X[c(3, 7, 11)] <- value       # leaves 205 values of phe_X
    x$y2[c(4, 7)] <- value              # leaves 206 of y2
    suppressMessages(
      remlf90(cbind(phe_X, y2) ~ 1, random = ~ bl, data = x,
              var.ini = list(bl = diag(c(2, 1)),
                             residuals = matrix(c(10, 5, 5, 4), 2)),
              progsf90.options = opt))
  }
  fit <- fit_mt(-99, 'missing -99')
  ref <- fit_mt(NA, NULL)
  expect_identical(listed_missing(fit), 7L)
  expect_identical(nobs(fit), 411L)
  ## an intercept in each trait
  expect_identical(attr(logLik(fit), 'nobs'), 409L)
  res <- unname(residuals(fit))
  expect_identical(which(is.na(res[, 1])), c(3L, 7L, 11L))
  expect_identical(which(is.na(res[, 2])), c(4L, 7L))
  ## The backend used the same values in both fits
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)))
  expect_equal(fit$var, ref$var)
  expect_equal(residuals(fit), residuals(ref))
  expect_equal(model.frame(fit), model.frame(ref))
})

test_that("the spatial diagnostics leave coded responses out (#262)", {
  fit_ar <- function(value, opt)
    suppressMessages(
      remlf90(phe_X ~ gg, data = coded(value),
              spatial = list(model = 'AR', coord = d[, c('x', 'y')],
                             rho = c(.8, .8), var.ini = 3),
              var.ini = list(residuals = 10), progsf90.options = opt))
  fit <- fit_ar(-99, 'missing -99')
  ref <- fit_ar(NA, NULL)
  expect_identical(listed_missing(fit), i)
  expect_equal(variogram(fit)$isotropic, variogram(ref)$isotropic)
  expect_equal(neighbour_residuals(fit)$statistic,
               neighbour_residuals(ref)$statistic)
  expect_equal(range(plot(fit, type = 'phenotype')$data$z, na.rm = TRUE),
               range(d$phe_X[-i]))
})
