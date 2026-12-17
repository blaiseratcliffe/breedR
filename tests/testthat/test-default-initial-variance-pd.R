### The default initial variance is positive definite after rounding (#201) ###
context("Default initial variance of strongly correlated traits (#201)")

## Smallest eigenvalue, from base R
min_eigen <- function(m)
  min(eigen(unname(as.matrix(m)), symmetric = TRUE, only.values = TRUE)$values)

## Fewest significant digits, from `from` on, at which the rounded matrix is
## positive definite: the rule of #201, restated
pd_digits <- function(m, from = 2) {
  k <- from
  while (min_eigen(signif(m, k)) <= 0) k <- k + 1
  k
}

## Heights at ages 3 and 4 in blocks 8 to 12 of site s3 of douglas: 204
## records, correlation 0.983. All of site s3 is the issue's example.
dg201 <- function() {
  dg <- droplevels(subset(douglas, site == 's3'))
  droplevels(subset(dg, block %in% levels(dg$block)[8:12]))
}

## Two traits with a sample correlation of exactly r and standard deviations s
two_traits <- function(r, s, n = 50) {
  set.seed(201)
  z <- qr.Q(qr(cbind(1, matrix(stats::rnorm(2 * n), n))))[, 2:3] * sqrt(n - 1)
  cbind(s[1] * z[, 1], s[2] * (r * z[, 1] + sqrt(1 - r^2) * z[, 2]))
}

## remlf90() up to the parameter file, written by the package's own writer
## into a directory of the test: no binaries involved. Returns its lines,
## none if it was not written.
write_parameters <- function(...) {
  pardir <- tempfile('issue201-')
  dir.create(pardir)
  on.exit(unlink(pardir, recursive = TRUE))
  real_write <- write.progsf90
  local_mocked_bindings(
    check_progsf90 = function(...) TRUE,
    write.progsf90 = function(pf90, dir) {
      real_write(pf90, pardir)
      stop('parameter file reached')
    },
    .package = 'breedR')
  expect_error(suppressMessages(remlf90(...)), 'parameter file reached')
  ## On main the call can stop before the file is written
  f <- file.path(pardir, 'parameters')
  if (file.exists(f)) readLines(f) else character()
}

## The n lines after the i-th '(CO)VARIANCES' and after 'RANDOM_RESIDUAL VALUES'
covariance_lines <- function(par, n, i = 1)
  par[which(par == '(CO)VARIANCES')[i] + seq_len(n)]
residual_lines <- function(par, n)
  par[which(par == 'RANDOM_RESIDUAL VALUES') + seq_len(n)]


test_that("the default for the issue's traits is positive definite, with a third significant digit (#201)", {
  dg <- dg201()
  expect_identical(nrow(dg), 204L)
  expect_gt(stats::cor(dg$H03, dg$H04, use = 'complete'), 0.98)
  hv <- unname(stats::var(dg[, c('H03', 'H04')], na.rm = TRUE))/2
  ## rounded to two significant digits, entry by entry, it is not
  expect_identical(signif(hv, 2), matrix(c(2900, 3500, 3500, 4200), 2))
  expect_lt(min_eigen(signif(hv, 2)), 0)

  v1 <- default_initial_variance(dg[, c('H03', 'H04')], dim = 1,
                                 cor.effect = 0.1, digits = 2)
  expect_gt(min_eigen(v1), 0)
  expect_identical(unname(v1), matrix(c(2950, 3460, 3460, 4190), 2))

  ## a two-dimensional effect: the same digits, whatever the order
  v2 <- default_initial_variance(dg[, c('H03', 'H04')], dim = 2,
                                 cor.effect = 0.1, digits = 2)
  expect_gt(min_eigen(v2), 0)
  expect_identical(sort(unique(as.vector(v2))),
                   c(295, 346, 419, 2950, 3460, 4190))
})

test_that("the default is positive definite for traits correlated up to 0.999 (#201)", {
  rs <- c(0.9, 0.95, 0.96, 0.97, 0.98, 0.981, 0.983, 0.99, 0.995, 0.999)
  ss <- list(c(1, 1), c(0.3, 7), c(56, 66), c(54.3, 64.8), c(3.1, 2.2),
             c(1, 30), c(0.05, 0.06))
  n_broken <- 0
  for (r in rs) for (s in ss) {
    x <- two_traits(r, s)
    H <- unname(stats::var(x))/2
    expect_equal(stats::cor(x)[1, 2], r)
    for (d in 1:2) {
      v <- default_initial_variance(x, dim = d, cor.effect = 0.1, digits = 2)
      expect_gt(min_eigen(v), 0)
    }
    ## Rounding to two digits that keeps it positive definite is kept as it
    ## was; otherwise the fewest more digits that do
    v <- unname(default_initial_variance(x, dim = 1, cor.effect = 0.1,
                                         digits = 2))
    broken <- min_eigen(signif(H, 2)) <= 0
    n_broken <- n_broken + broken
    expect_identical(v, signif(H, if (broken) pd_digits(H, 3) else 2))
  }
  ## the sweep covers both kinds
  expect_gt(n_broken, 5)
  expect_lt(n_broken, length(rs) * length(ss))
})

test_that("three strongly correlated traits get a positive definite default (#201)", {
  set.seed(2011)
  n <- 200
  z <- stats::rnorm(n)
  x <- cbind(z + stats::rnorm(n, sd = 0.1), 3 * z + stats::rnorm(n, sd = 0.3),
             50 * z + stats::rnorm(n, sd = 6))
  H <- unname(stats::var(x))/2
  expect_lt(min_eigen(signif(H, 2)), 0)
  for (d in 1:2)
    expect_gt(min_eigen(default_initial_variance(x, dim = d, cor.effect = 0.1,
                                                 digits = 2)), 0)
})

test_that("the issue's other examples get a positive definite default (#201)", {
  ## globulus$phe_X and a second trait phe_X + rnorm(n)
  set.seed(18)
  y <- globulus$phe_X + stats::rnorm(nrow(globulus))
  x <- cbind(globulus$phe_X, y)
  expect_lt(min_eigen(signif(stats::var(x)/2, 2)), 0)
  for (d in 1:2)
    expect_gt(min_eigen(default_initial_variance(x, dim = d, cor.effect = 0.1,
                                                 digits = 2)), 0)

  ## the seeds for which the unseeded traits of test-checks.R failed
  for (s in c(70, 362, 395, 441, 468, 592, 800, 883)) {
    set.seed(s)
    x <- cbind(stats::rnorm(4), stats::rnorm(4, sd = 2))
    for (d in 1:2)
      expect_gt(min_eigen(default_initial_variance(x, dim = d, cor.effect = 0.1,
                                                   digits = 2)), 0)
  }
})

test_that("a default that was positive definite is unchanged (#201)", {
  ## The two-digit rounding, restated
  psi <- matrix(c(1, 0.1, 0.1, 1), 2)
  set.seed(1)
  x <- list(larix = larix[, c('LAS', 'DOS')],
            douglas = douglas[douglas$site == 's3', c('H04', 'C13')],
            globulus = cbind(globulus$phe_X,
                             globulus$phe_X + stats::rnorm(nrow(globulus))))
  for (xi in x) {
    H <- unname(stats::var(as.matrix(xi), na.rm = TRUE))/2
    expect_gt(min_eigen(signif(H, 2)), 0)
    expect_identical(unname(default_initial_variance(xi, dim = 1,
                                                     cor.effect = 0.1,
                                                     digits = 2)),
                     signif(H, 2))
  }
  ## one trait, one- and two-dimensional effects
  y <- globulus$phe_X
  h <- stats::var(y)/2
  expect_identical(c(default_initial_variance(y, dim = 1, cor.effect = 0.1,
                                              digits = 2)), signif(h, 2))
  expect_identical(unname(default_initial_variance(y, dim = 2, cor.effect = 0.1,
                                                   digits = 2)),
                   signif(h * psi, 2))
  ## unrounded: untouched
  expect_equal(unname(default_initial_variance(x$larix)),
               unname(stats::var(x$larix, na.rm = TRUE))/2)
})

test_that("remlf90() starts the issue's two-trait fit from the default (#201)", {
  dg <- dg201()
  ## a random block effect: on main, 'block must be a SPD matrix in the
  ## var.ini specification'
  par <- write_parameters(cbind(H03, H04) ~ orig, random = ~ block, data = dg)
  expect_identical(covariance_lines(par, 2), c('2950 3460', '3460 4190'))
  expect_identical(residual_lines(par, 2), c('2950 3460', '3460 4190'))

  ## an additive genetic effect: on main, 'var.ini must be a SPD matrix in the
  ## genetic component.'
  ped <- suppressWarnings(build_pedigree(c('self', 'dad', 'mum'), data = dg))
  par <- write_parameters(cbind(H03, H04) ~ orig,
                          genetic = list(model = 'add_animal', pedigree = ped,
                                         id = 'self'),
                          data = dg)
  expect_identical(covariance_lines(par, 2), c('2950 3460', '3460 4190'))
  expect_identical(residual_lines(par, 2), c('2950 3460', '3460 4190'))
})
