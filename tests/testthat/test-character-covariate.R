context("Character covariates in fixed (#130)")

## build.mf() reads the data frame from the variable 'data' of the frame
## it is called from
mf_of <- function(fixed, data, random = NULL)
  build.mf(call('remlf90', fixed = fixed, random = random, data = quote(data)))

## The parameter file and data file progsf90() writes for a model
pf90_files <- function(fixed, data, random = NULL) {
  mf <- mf_of(fixed, data, random)
  rnd <- if (is.null(random)) character(0) else attr(terms(random), 'term.labels')
  eff <- build.effects(mf, genetic = NULL, spatial = NULL, generic = NULL,
                       var.ini = sapply(c(rnd, 'residuals'), function(x) 1))
  dir <- tempfile('i130'); dir.create(dir); on.exit(unlink(dir, recursive = TRUE))
  write.progsf90(progsf90(mf, weights = NULL, eff, res.var.ini = 1), dir)
  list(parameters = readLines(file.path(dir, 'parameters')),
       data = readLines(file.path(dir, 'data')))
}

n <- 40
dat_f <- data.frame(y    = rep(c(9, 11, 10, 12, 8), 8) + rep(1:4, each = 10),
                    site = gl(4, 10, labels = LETTERS[1:4]),
                    x    = seq(-1, 1, length.out = n),
                    blk  = gl(5, 1, n),
                    flag = rep(c(TRUE, FALSE), n / 2),
                    date = as.Date('2020-01-01') + rep(0:3, each = 10))
dat_c <- transform(dat_f, site = as.character(site), blk = as.character(blk))

test_that("a character covariate in fixed adds no intercept, as a factor", {
  mf_f <- mf_of(y ~ site, dat_f)
  mf_c <- mf_of(y ~ site, dat_c)
  expect_false('Intercept' %in% names(mf_c))
  expect_identical(names(mf_c), names(mf_f))
  expect_identical(attr(attr(mf_c, 'terms'), 'term.types'),
                   attr(attr(mf_f, 'terms'), 'term.types'))
  expect_identical(mf_c$site, mf_f$site)
})

test_that("a column of class 'other' (a Date) counts as categorical", {
  mf_d <- mf_of(y ~ date, dat_f)
  mf_f <- mf_of(y ~ date, transform(dat_f, date = factor(date)))
  expect_identical(attr(terms(model.frame(y ~ date, dat_f)), 'dataClasses')[['date']], 'other')
  expect_false('Intercept' %in% names(mf_d))
  expect_identical(names(mf_d), names(mf_f))
  expect_identical(mf_d$date, mf_f$date)
})

test_that("a character covariate next to a numeric one adds no intercept", {
  expect_identical(names(mf_of(y ~ site + x, dat_c)), c('y', 'site', 'x'))
  expect_identical(names(mf_of(y ~ site + x, dat_c)),
                   names(mf_of(y ~ site + x, dat_f)))
})

test_that("character random terms do not change the intercept decision", {
  ## no categorical fixed effect: the intercept stays, whatever blk's class
  expect_identical(names(mf_of(y ~ x, dat_c, ~ blk)), c('y', 'Intercept', 'x', 'blk'))
  expect_identical(names(mf_of(y ~ x, dat_c, ~ blk)), names(mf_of(y ~ x, dat_f, ~ blk)))
  expect_identical(names(mf_of(y ~ 1, dat_c, ~ blk)), names(mf_of(y ~ 1, dat_f, ~ blk)))
  ## a categorical fixed effect removes it in both forms
  expect_identical(names(mf_of(y ~ site, dat_c, ~ blk)), names(mf_of(y ~ site, dat_f, ~ blk)))
})

test_that("a logical covariate keeps the intercept (a 0/1 covariate)", {
  mf <- mf_of(y ~ flag, dat_f)
  expect_identical(names(mf), c('y', 'Intercept', 'flag'))
  expect_identical(attr(attr(mf, 'terms'), 'dataClasses')[['flag']], 'logical')
})

test_that("the parameter and data files of the character and factor forms are identical", {
  expect_identical(pf90_files(y ~ site, dat_c), pf90_files(y ~ site, dat_f))
  expect_identical(pf90_files(y ~ site + x, dat_c, ~ blk),
                   pf90_files(y ~ site + x, dat_f, ~ blk))
})
