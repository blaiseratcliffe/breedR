### NA in the response together with an option 'missing' of the user (#332) ###
context("NA in the response beside a user's option 'missing' (#332)")

## 3 blocks of globulus: 208 records, all observed but for the ones in i
d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))
i <- c(3L, 7L, 11L, 15L, 20L, 25L)
with_y <- function(...) {
  d$phe_X[i] <- c(...)
  d
}
mixed <- with_y(rep(-99, 4), NA, NA)
fit_gl <- function(data, opt = NULL)
  suppressMessages(remlf90(phe_X ~ gg, random = ~ bl, data = data,
                           progsf90.options = opt))

## What the backend says that it read: the number of records, and the records
## without any observation
n_read <- function(fit)
  as.integer(sub('^ *Read *([0-9]+) records.*', '\\1',
                 grep('^ *Read *[0-9]+ records', fit$reml$output,
                      value = TRUE)))
listed_missing <- function(fit) {
  x <- grep('All traits are missing.*line=', fit$reml$output, value = TRUE)
  sort(as.integer(sub('.*line= *', '', x)))
}
expect_same_fit <- function(fit, ref) {
  expect_identical(n_read(fit), 208L)
  expect_identical(listed_missing(fit), i)
  expect_identical(nobs(fit), 202L)
  expect_equal(as.numeric(logLik(fit)), as.numeric(logLik(ref)))
  expect_equal(fit$var, ref$var, tolerance = 1e-4)
  expect_equal(residuals(fit), residuals(ref), tolerance = 1e-4)
}
## NA in the data and no option
ref <- fit_gl(with_y(NA))

test_that("NA beside coded responses gives the fit without them (#332)", {
  expect_identical(nrow(d), 208L)
  expect_same_fit(ref, ref)
  fit <- fit_gl(mixed, 'missing -99')
  expect_same_fit(fit, ref)
  expect_identical(which(is.na(unname(model.frame(fit)$phe_X))), i)
  ## the backend reads the code -99.9 as -99
  expect_same_fit(fit_gl(with_y(NA), 'missing -99.9'), ref)
  ## and the data as R writes them: 1e+05
  expect_same_fit(fit_gl(with_y(NA), 'missing 100000'), ref)
  ## a second option has no effect, even if the first has no value
  expect_same_fit(fit_gl(with_y(NA), c('missing', 'missing -99')), ref)
})

test_that("a fit is refitted from its model frame (#332)", {
  fit <- fit_gl(with_y(-99), 'missing -99')
  expect_same_fit(fit, ref)
  expect_same_fit(fit_gl(model.frame(fit), 'missing -99'), ref)
})

test_that("a function of variances can be named with 'missing' (#332)", {
  fit <- fit_gl(with_y(NA),
                'se_covar_function missing_h2 G_2_2_1_1/(G_2_2_1_1+R_1_1)')
  expect_same_fit(fit, ref)
})

test_that("the default starting values leave coded responses out (#332)", {
  residual_start <- function(fit) {
    p <- readLines(file.path(fit$reml$dir, 'parameters'))
    as.numeric(p[grep('RANDOM_RESIDUAL', p) + 1])
  }
  ## half the variance of the 202 observed responses, to 2 digits
  start <- signif(var(d$phe_X[-i]) / 2, 2)
  expect_equal(residual_start(ref), start)
  for (data in list(with_y(-99), mixed)) {
    fit <- fit_gl(data, 'missing -99')
    expect_equal(residual_start(fit), start)
    expect_identical(fit$reml$rounds, ref$reml$rounds)
  }
})

test_that("gibbsf90() reads every record (#332)", {
  run <- function(data, opt = NULL)
    suppressMessages(gibbsf90(phe_X ~ gg, random = ~ bl, data = data,
                              var.ini = list(bl = 1, residuals = 10),
                              n_samples = 200, burnin = 20, thin = 10,
                              seed = c(11, 22), progsf90.options = opt))
  fit <- run(mixed, 'missing -99')
  expect_true(any(grepl('read +208 +records', fit$output)))
  expect_true(any(grepl('Missing traits found in +6 +records', fit$output)))
  ## the same seeds, and the same records for the sampler
  expect_equal(fit$solutions, run(with_y(NA))$solutions)
})
