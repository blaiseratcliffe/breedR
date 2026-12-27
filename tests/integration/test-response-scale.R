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
  expect_warning(fit(1e5), 'multiply the response by 1e-0[56]')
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

## Two traits in a balanced one-way design: REML is the MANOVA estimator,
## G = (MSB - MSW) / n and R = MSW, computed here. `two_traits()` gives two
## responses of variance v, with `G` the covariances of their group effects beside
## residuals of variances near 0.7.
two_traits <- function(v, seed, G = matrix(c(.3, .1, .1, .35), 2)) {
  set.seed(seed)
  g <- gl(20, 10)
  u <- matrix(rnorm(40), 20) %*% chol(G)
  z <- u[g, ] + matrix(rnorm(400), 200) %*% chol(matrix(c(.7, .2, .2, .65), 2))
  z <- sweep(z, 2, apply(z, 2, sd), '/')
  y <- sweep(z, 2, sqrt(v), '*') + rep(5 * sqrt(v), each = 200)
  data.frame(g, a = y[, 1], b = y[, 2])
}
manova <- function(d) {
  y <- cbind(d$a, d$b)
  m <- rowsum(y, d$g) / 10
  W <- crossprod(y - m[d$g, ]) / 180
  B <- 10 * crossprod(scale(m, scale = FALSE)) / 19
  list(g = (B - W) / 10, Residual = W)
}
fit2 <- function(d) suppressMessages(remlf90(cbind(a, b) ~ 1, random = ~ g, data = d))
## Each (co)variance relative to the standard deviations of its two traits
expect_manova <- function(f, d, tolerance = 2e-4) {
  ref <- manova(d)
  total <- sqrt(diag(ref$g + ref$Residual))
  for (x in c('g', 'Residual'))
    expect_equal(max(abs(unname(f$var[[x, 1]]) - ref[[x]]) / outer(total, total)), 0, tolerance = tolerance)
}
## The S.E. are those of the same data with both traits of variance 12, in the
## units of each fit
expect_same_se <- function(f, one, v) {
  k <- outer(sqrt(v / 12), sqrt(v / 12))
  for (x in c('g', 'Residual'))
    expect_equal(max(abs(unname(f$var[[x, 2]]) / k / unname(one$var[[x, 2]]) - 1)), 0, tolerance = 2e-3)
}

test_that("two large traits, or a large one beside an ordinary one, are fitted right (#344)", {
  one <- fit2(two_traits(c(12, 12), 344))
  for (v in list(c(1, 9e6), c(9e6, 9e6), c(9e3, 1e-3))) {
    d <- two_traits(v, 344)
    expect_warning(f <- fit2(d), NA)
    expect_manova(f, d)
    expect_same_se(f, one, v)
  }
})

test_that("a small trait beside a larger one does not stop early (#344)", {
  one <- fit2(two_traits(c(12, 12), 3, diag(c(.09, 1))))
  for (v in list(c(1.1e-5, .02), c(1e-4, .02), c(1.1e-5, 12))) {
    d <- two_traits(v, 3, diag(c(.09, 1)))
    expect_warning(f <- fit2(d), NA)
    expect_manova(f, d)
    expect_same_se(f, one, v)
  }
})

test_that("density and yield are fitted with BLUPF90+'s own limits, and warned of (#344)", {
  d <- two_traits(c(7.2e-4, 2.2e5), 344)
  expect_warning(f <- fit2(d), 'differ by a factor of more than 1e\\+07.*multiply .a. by 100.*multiply .b. by 0.001')
  expect_length(grep('^OPTION (conv_crit|tol|set_eig)', readLines(file.path(f$reml$dir, 'parameters'))), 0L)
  expect_manova(f, d)
  ## as the warning says
  expect_warning(fit2(transform(d, a = a * 100, b = b * 0.001)), NA)
})
