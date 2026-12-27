### Fits of a response of small or large scale (#344) ###
context("Fits of a response of small or large scale (#344)")

## A balanced one-way design: with a mean square between groups above the one
## within, REML is the ANOVA estimator, computed here in the units of each fit.
set.seed(344)
n_g <- 20L; n_r <- 10L
dat <- data.frame(g = gl(n_g, n_r))
dat$y <- 12 + rnorm(n_g, 0, 1.5)[dat$g] + rnorm(n_g * n_r, 0, 3)
anova_reml <- function(y) {
  ms <- anova(lm(y ~ dat$g))[['Mean Sq']]
  c(g = (ms[1] - ms[2]) / n_r, Residual = ms[2])
}
## Large-sample S.E. of the ANOVA estimates, from the variances of the two mean squares
anova_se <- function(y) {
  ms <- anova(lm(y ~ dat$g))[['Mean Sq']]
  v <- 2 * ms^2 / c(n_g - 1, n_g * (n_r - 1))
  c(g = sqrt(sum(v)) / n_r, Residual = sqrt(v[2]))
}
fit <- function(k, ...) {
  d <- transform(dat, y = y * k)
  suppressMessages(remlf90(y ~ 1, random = ~ g, data = d, ...))
}
## BLUPF90+ prints five significant digits
close_to <- function(object, expected) expect_equal(unname(object / expected), rep(1, length(expected)), tolerance = 2e-4)

test_that("remlf90() gives the REML estimates whatever the units of the response (#344)", {
  expect_gt(anova_reml(dat$y)[['g']], 1)
  one <- fit(1)
  for (k in c(5e-4, 2e-3, 1, 100, 700)) {
    expect_warning(f <- fit(k), NA)
    close_to(f$var[, 'Estimated variances'], anova_reml(dat$y * k))
    close_to(f$var[, 'S.E.'], anova_se(dat$y * k))
    ## the likelihood of the same model, apart from the Jacobian of the units
    expect_equal(f$fit[['-2logL']] - one$fit[['-2logL']], 2 * (n_g * n_r - 1) * log(k), tolerance = 1e-6)
    expect_equal(fitted(f) / k, fitted(one), tolerance = 1e-5)
  }
})

test_that("so does EM-REML for a large response (#344)", {
  expect_warning(f <- fit(700, method = 'em'), NA)
  close_to(as.matrix(f$var)[, 1], anova_reml(dat$y * 700))
})

test_that("a response beyond the range that the options cover is warned of (#344)", {
  expect_warning(fit(1e5), 'multiply it by 1e-0[56]')
})


test_that("a fit that ends at the round of its limit has converged, and cont = TRUE resumes one (#344)", {
  full <- fit(5e-4)
  expect_warning(f <- fit(5e-4, progsf90.options = paste('maxrounds', full$reml$rounds)), NA)
  expect_identical(f$var, full$var)
  log <- tempfile()
  on.exit(unlink(log))
  expect_warning(first <- fit(5e-4, progsf90.options = 'maxrounds 2', progress_file = log))
  expect_true(all(is.na(first$var[, 'Estimated variances'])))
  again <- suppressMessages(fit(5e-4, progress_file = log, cont = TRUE))
  close_to(again$var[, 'Estimated variances'], anova_reml(dat$y * 5e-4))
  close_to(again$var[, 'S.E.'], anova_se(dat$y * 5e-4))
})
