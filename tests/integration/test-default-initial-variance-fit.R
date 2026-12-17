### Fits of strongly correlated traits from the default initial variances (#201) ###
context("Fits of strongly correlated traits from the default initial variances (#201)")

## Heights at ages 3 and 4 in blocks 8 to 12 of site s3 of douglas: 204
## records, correlation 0.983. Half their covariance rounded to two
## significant digits is not positive definite, and the fits below stopped
## before the backend ran (all of site s3 is the issue's example).
dg <- droplevels(subset(douglas, site == 's3'))
dg <- droplevels(subset(dg, block %in% levels(dg$block)[8:12]))

test_that("a two-trait fit of traits correlated 0.98 runs from the default, to the fit from the unrounded start (#201)", {
  expect_identical(nrow(dg), 204L)
  fit <- suppressMessages(
    remlf90(cbind(H03, H04) ~ orig, random = ~ block, data = dg,
            progsf90.options = 'maxrounds 100'))
  ## The same model from half the covariance of the traits, unrounded, given
  ## as var.ini: the same estimates at convergence. The backend prints 5
  ## significant digits, and stops at a change in logL below 1e-12; the two
  ## starts converge in about 40 and 50 rounds.
  hv <- stats::var(dg[, c('H03', 'H04')], na.rm = TRUE)/2
  ref <- suppressMessages(
    remlf90(cbind(H03, H04) ~ orig, random = ~ block, data = dg,
            var.ini = list(block = hv, residuals = hv),
            progsf90.options = 'maxrounds 100'))
  expect_equal(fit$fit[['-2logL']], ref$fit[['-2logL']], tolerance = 1e-6)
  for (vc in c('block', 'Residual'))
    expect_equal(fit$var[[vc, 'Estimated variances']],
                 ref$var[[vc, 'Estimated variances']], tolerance = 1e-4)
})

test_that("an additive genetic two-trait fit of the same traits runs from the default (#201)", {
  ## Two rounds show that the backend runs
  ped <- suppressWarnings(build_pedigree(c('self', 'dad', 'mum'), data = dg))
  expect_warning(
    fit <- suppressMessages(
      remlf90(cbind(H03, H04) ~ orig,
              genetic = list(model = 'add_animal', pedigree = ped, id = 'self'),
              data = dg, progsf90.options = 'maxrounds 2')),
    'did not converge')
  expect_true(is.finite(fit$fit[['-2logL']]))
  expect_identical(fit$reml$rounds, 2)
})
