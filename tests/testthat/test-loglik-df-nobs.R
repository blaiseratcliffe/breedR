context("logLik(), nobs(), AIC() and BIC() of a fit (#199, #202, #203)")

## A fit built by hand, without the backend: the given fixed effects and a
## random effect of 'group', with the two parameter-count lines of BLUPF90+
## (an I12 field, as the backend prints them) and the given -2logL. Its
## output has no statistics of FSPAK, so the rank of the fixed effects is
## computed in R.
fit_by_hand <- function(data, fixed, free, total, m2logL = 100,
                        weights = NULL) {
  mf <- build.mf(call('remlf90', fixed = fixed, random = ~ group,
                      data = quote(data)))
  ntraits <- NCOL(model.response(mf))
  effects <- build.effects(mf, NULL, NULL, NULL,
                           list(group = diag(ntraits)))
  out <- c(' IJA4 version',
           sprintf(' # free parameters=%12d', free),
           sprintf(' # parameters=%12d', total))
  structure(
    list(mf = mf, effects = effects, weights = weights,
         reml = list(output = out),
         fit = list(`-2logL` = m2logL, AIC = m2logL + 2 * free)),
    class = c('breedR', 'remlf90'))
}

## The fits of the issue #40 fixtures inst/testdata/issue40_capped_*.{log,sol}
## (BLUPF90+ 2.73, see inst/testdata/index.json), without the echo of their
## iteration cap, as parse_issue40_fixture() in test-parse_results.R builds
## them. Model y ~ x + random g, 300 records; two traits in the EM one.
issue40_fit <- function(key, fixed, method, var.ini) {
  data <- issue40_data()
  mf <- build.mf(call('remlf90', fixed = fixed, random = ~ g,
                      data = quote(data)))
  effects <- build.effects(mf, NULL, NULL, NULL, var.ini)
  out <- readLines(file.path(testdata, paste0(key, '.log')))
  out <- out[!grepl('maximum number of iterations', out, fixed = TRUE)]
  fit <- parse_results(file.path(testdata, paste0(key, '.sol')), effects, mf,
                       out, method, quote(remlf90()))
  class(fit) <- c('breedR', 'remlf90')
  fit
}

## Twelve records; 'a' and 'b' are factors coded with all their levels, so the
## design of y ~ a + b has 3 + 2 = 5 columns and rank 3 + 2 - 1 = 4
dat12 <- data.frame(
  y = c(11, 4, 19, 7, 15, 9, 2, 13, 8, 12, 5, 16),
  a = factor(rep(c('a1', 'a2', 'a3'), 4)),
  b = factor(rep(c('b1', 'b2'), each = 6)),
  x = c(0.3, 1.2, 2.5, 0.7, 1.9, 3.1, 0.2, 2.2, 1.4, 2.8, 0.9, 1.6),
  group = factor(rep(1:4, 3)))


test_that("df counts each estimated covariance once, as the backend's AIC does (#199)", {
  ## Two traits: a 2 x 2 matrix for g and one for the residual, each with
  ## two variances and one covariance: 6 parameters. The backend prints
  ## '# free parameters= 6' and '# parameters= 8', and its AIC is
  ## -2logL + 2 * 6.
  expect_false(anyNA(issue40_data()[c('y', 'y2')]))
  vi <- list(g = matrix(c(3.4, .92, .92, .76), 2))
  fit <- issue40_fit('issue40_capped_em_mt', cbind(y, y2) ~ x, 'em', vi)
  m2logL <- fit$fit[['-2logL']]
  expect_equal(fit$fit$AIC - m2logL, 12)          # the backend's own penalty
  ll <- logLik(fit)
  expect_identical(attr(ll, 'df'), 6)
  expect_equal(AIC(fit), fit$fit$AIC)
  expect_equal(AIC(fit), m2logL + 2 * 6)
  expect_equal(AIC(fit), extractAIC(fit))
  expect_equal(summary(fit)$model.fit$AIC, fit$fit$AIC)
  ## 300 records with both traits observed: 600 values; y ~ x has an
  ## intercept and a covariate in each trait, rank 2 + 2
  expect_equal(BIC(fit), m2logL + log(600 - 4) * 6)
  expect_equal(summary(fit)$model.fit$BIC, BIC(fit))
})


test_that("a single-trait fit without covariances keeps its count (#199)", {
  ## g and the residual: 2 parameters; both lines of the backend say 2
  fit <- issue40_fit('issue40_capped_ai', y ~ x, 'ai', list(g = 3.4))
  expect_identical(attr(logLik(fit), 'df'), 2)
  expect_equal(AIC(fit), fit$fit$AIC)
  expect_equal(fit$fit$AIC - fit$fit[['-2logL']], 4)
  expect_equal(BIC(fit), fit$fit[['-2logL']] + log(300 - 2) * 2)
})


test_that("df is read from '# free parameters=', and unknown without it (#199)", {
  ## The competition model of one trait: the direct and competition genetic
  ## variances and their covariance, pec and the residual: 5 parameters,
  ## printed by BLUPF90+ 2.73 as 5 free and 6 in all
  fit <- fit_by_hand(dat12, y ~ a, free = 5, total = 6, m2logL = 50)
  expect_identical(attr(logLik(fit), 'df'), 5)
  expect_equal(AIC(fit), 50 + 2 * 5)

  ## An output with only the count of both triangles has no usable count
  fit$reml$output <- fit$reml$output[!grepl('free', fit$reml$output)]
  expect_identical(attr(logLik(fit), 'df'), 'unknown')
  expect_error(AIC(logLik(fit)))
  expect_equal(summary(fit)$model.fit$AIC, fit$fit$AIC)

  ## and neither has a free count without a number
  fit$reml$output <- c(fit$reml$output, ' # free parameters= ******')
  expect_identical(attr(logLik(fit), 'df'), 'unknown')
})


test_that("logLik(REML = FALSE) is refused: the backend has no ML likelihood (#203)", {
  fit <- fit_by_hand(dat12, y ~ a, free = 2, total = 2)
  expect_error(logLik(fit, REML = FALSE), 'maximum likelihood')
  expect_equal(as.numeric(logLik(fit)), -50)
  expect_equal(as.numeric(logLik(fit, REML = TRUE)), -50)
})


test_that("the nobs attribute subtracts the rank of the fixed effects (#203)", {
  ## y ~ a + b: 12 records, rank 4 (see dat12); 2 variance parameters
  fit <- fit_by_hand(dat12, y ~ a + b, free = 2, total = 2, m2logL = 80)
  ll <- logLik(fit)
  expect_identical(attr(ll, 'nall'), 12L)
  expect_identical(attr(ll, 'nobs'), 12L - 4L)
  expect_equal(BIC(fit), 80 + log(8) * 2)

  ## y ~ a + x: 3 levels and a covariate, rank 4
  fit <- fit_by_hand(dat12, y ~ a + x, free = 2, total = 2, m2logL = 80)
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 4L)

  ## y ~ x: an intercept and a covariate, rank 2
  fit <- fit_by_hand(dat12, y ~ x, free = 2, total = 2, m2logL = 80)
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 2L)
})


test_that("nobs() leaves out missing responses and records of weight zero (#202)", {
  d <- dat12
  d$y[c(2, 5)] <- NA
  fit <- fit_by_hand(d, y ~ a + b, free = 2, total = 2, m2logL = 80)
  expect_identical(nobs(fit), 10L)
  expect_identical(attributes(logLik(fit))[c('nall', 'nobs')],
                   list(nall = 10L, nobs = 10L - 4L))

  ## A weight of zero on record 9, and one of zero on record 5, whose
  ## response is missing anyway: 9 values
  w <- c(1, 2, .5, 1, 0, 1, 1, 1, 0, 1, 3, 1)
  fit <- fit_by_hand(d, y ~ a + b, free = 2, total = 2, m2logL = 80,
                     weights = w)
  expect_identical(nobs(fit), 9L)
  expect_identical(attr(logLik(fit), 'nobs'), 9L - 4L)
  expect_equal(BIC(fit), 80 + log(5) * 2)

  ## Level a3 (records 3, 6, 9, 12) with no value left: rank 2 + 2 - 1 = 3
  d$y[c(3, 6, 12)] <- NA
  fit <- fit_by_hand(d, y ~ a + b, free = 2, total = 2, m2logL = 80,
                     weights = w)
  expect_identical(nobs(fit), 6L)
  expect_identical(attr(logLik(fit), 'nobs'), 6L - 3L)
})


test_that("a multi-trait nobs() counts the observed values (#202, #203)", {
  d <- dat12[1:8, ]
  d$y2 <- c(3, 1, 4, 1, 5, 9, 2, 6)
  d$y[3] <- NA                     # y: 7 values
  d$y2[c(1, 3, 6)] <- NA           # y2: 5 values; record 3 has none
  ## y ~ a in each trait: rank 3 for y; y2 has no value of a3 (records 3
  ## and 6), so rank 2
  fit <- fit_by_hand(d, cbind(y, y2) ~ a, free = 6, total = 8, m2logL = 90)
  expect_identical(nobs(fit), 7L + 5L)
  ll <- logLik(fit)
  expect_identical(attr(ll, 'nall'), 12L)
  expect_identical(attr(ll, 'nobs'), 12L - (3L + 2L))
  expect_equal(BIC(fit), 90 + log(7) * 6)

  ## a weight of zero takes the record out of both traits
  w <- c(1, 1, 1, 1, 1, 1, 1, 0)
  fit <- fit_by_hand(d, cbind(y, y2) ~ a, free = 6, total = 8, m2logL = 90,
                     weights = w)
  expect_identical(nobs(fit), 6L + 4L)
})


test_that("the counts do not depend on the order of the records", {
  d <- dat12
  d$y[c(2, 5)] <- NA
  w <- c(1, 2, .5, 1, 0, 1, 1, 1, 0, 1, 3, 1)
  o <- c(7, 12, 3, 1, 10, 5, 8, 2, 11, 4, 9, 6)
  fit <- fit_by_hand(d, y ~ a + b, free = 2, total = 2, weights = w)
  rev <- fit_by_hand(d[o, ], y ~ a + b, free = 2, total = 2, weights = w[o])
  expect_identical(nobs(rev), nobs(fit))
  expect_identical(attributes(logLik(rev)), attributes(logLik(fit)))
  expect_equal(BIC(rev), BIC(fit))
})


test_that("the rank counts the columns the backend gets for each fixed effect (#203)", {
  ## A factor with a single level is one column of ones: with a, rank 3
  d <- transform(dat12, s = factor('only'), l = x > 1.5)
  fit <- fit_by_hand(d, y ~ a + s, free = 2, total = 2)
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 3L)
  ## A logical covariate is one column of 0 and 1: with a, rank 4
  fit <- fit_by_hand(d, y ~ a + l, free = 2, total = 2)
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 4L)
})


test_that("columns in the span of the largest factor add nothing to the rank (#203)", {
  ## Nine records, three in each level of f. z is constant within the levels
  ## of f, and its mean in a level of three records of 0.1 is not exactly
  ## 0.1; h is nested in f; u varies within the levels and is far from 0.
  ## Rank: 3 for f, 0 for z and h, 1 for u.
  d <- data.frame(y = c(5, 3, 8, 1, 9, 2, 6, 4, 7),
                  f = factor(rep(c('f1', 'f2', 'f3'), each = 3)),
                  group = factor(rep(1:3, 3)))
  d$z <- c(0.1, 0.7, 0.3)[d$f]
  d$h <- factor(c('h1', 'h1', 'h2')[d$f])
  d$u <- 1e5 + c(0.2, 1.1, 0.5, 0.9, 0.4, 1.3, 0.8, 0.1, 0.6)
  fit <- fit_by_hand(d, y ~ f + z + h, free = 2, total = 2)
  expect_identical(attr(logLik(fit), 'nobs'), 9L - 3L)
  fit <- fit_by_hand(d, y ~ f + z + h + u, free = 2, total = 2)
  expect_identical(attr(logLik(fit), 'nobs'), 9L - 4L)
  ## u alone, with the intercept: rank 2
  fit <- fit_by_hand(d, y ~ u, free = 2, total = 2)
  expect_identical(attr(logLik(fit), 'nobs'), 9L - 2L)
})


## The lines of the statistics of FSPAK that give the rank, as BLUPF90+ 2.73
## prints them
fspak <- function(dimension, rank)
  c('              SPARSE STATISTICS',
    sprintf('      DIMENSION OF MATRIX     =%24d', dimension),
    sprintf('      RANK                    =%24d', rank),
    '      STORAGE AVAILABLE       =                      919')

test_that("the rank of the fixed effects is the backend's when its output gives it (#203)", {
  ## y ~ a + u: 3 levels and a covariate 1e5 + x, rank 4 in R. 4 levels of
  ## group: 4 random equations, 8 in all. The backend took u as redundant
  ## (as BLUPF90+ does with a covariate this far from 0 for its spread) and
  ## found 3 + 4 equations not singular: the rank is 3.
  d <- transform(dat12, u = 1e5 + x)
  fit <- fit_by_hand(d, y ~ a + u, free = 2, total = 2)
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 4L)
  out <- fit$reml$output
  fit$reml$output <- c(out, fspak(8, 7))
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 3L)
  ## the last statistics count
  fit$reml$output <- c(out, fspak(8, 8), fspak(8, 7))
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 3L)
  ## a count the fixed equations cannot have, or a missing line (as with
  ## OPTION use_yams, which prints only ' rank='), leaves it to R
  fit$reml$output <- c(out, fspak(8, 9))
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 4L)
  fit$reml$output <- c(out, fspak(8, 3))
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 4L)
  fit$reml$output <- c(out, ' rank=           7')
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 4L)

  ## two traits, no missing values: 3 + 3 fixed and 8 random equations
  d$y2 <- d$y + d$x
  fit <- fit_by_hand(d, cbind(y, y2) ~ a, free = 6, total = 8)
  fit$reml$output <- c(fit$reml$output, fspak(14, 14))
  expect_identical(attr(logLik(fit), 'nobs'), 24L - 6L)
})

test_that("the rank is computed in R where the random equations can be singular (#203)", {
  d <- transform(dat12, y2 = y + x)
  ## group excluded from the second trait: its 4 equations of that trait are
  ## empty, and the backend counts 6 + 4 not singular of 14
  fit <- fit_by_hand(d, cbind(y, y2) ~ a, free = 4, total = 4)
  fit$effects$group$trait.active <- c(TRUE, FALSE)
  fit$reml$output <- c(fit$reml$output, fspak(14, 10))
  expect_identical(attr(logLik(fit), 'nobs'), 24L - 6L)

  ## a generic effect given by a precision matrix, which can be singular:
  ## a backend count of 2 + 4 of 7 would give a rank of 2, not 3
  fit <- fit_by_hand(d, y ~ a, free = 2, total = 2)
  g <- fit$effects$group$effects[[1]]
  class(g) <- c('generic', class(g))
  g$structure.type <- 'precision'
  fit$effects$group$effects[[1]] <- g
  fit$reml$output <- c(fit$reml$output, fspak(7, 6))
  expect_identical(attr(logLik(fit), 'nobs'), 12L - 3L)
})
