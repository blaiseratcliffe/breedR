### Order of the default initial variance of a competition model (#252) ###
context("Order of the default initial variance of a competition model (#252)")

## BLUPF90+ reads the (CO)VARIANCES of a RANDOM_GROUP of several effects over
## several traits effect-major, trait-inner: for the direct (d) and the
## competition (c) effect of two traits, rows and columns d.t1, d.t2, c.t1,
## c.t2. See the BLUPF90 manual (Misztal et al., 2014-2022), 'Parameter file
## for application programs': in its 2-trait maternal example, effect 6 is
## absent from trait 1, and the third row and column of the group's
## (CO)VARIANCES are 0. The default is half the covariance of the traits, H,
## for each effect, with a correlation of 0.1 between the two effects.

## 16 unrelated trees on a 4 x 4 grid. Two traits whose half covariance
## matrix H is 2, 1; 1, 8 (up to rounding): u and v have mean 0, variance 1,
## and are orthogonal.
d252 <- function() {
  u <- rep(c(1, -1), 8) * sqrt(15)/4
  v <- rep(c(1, 1, -1, -1), 4) * sqrt(15)/4
  d <- expand.grid(x = 1:4, y = 1:4)
  d$id <- 1:16
  d$blk <- factor(rep(1:4, each = 4))
  d$y1 <- 10 + 2 * u
  d$y2 <- 50 + u + sqrt(15) * v
  d
}
ped252 <- data.frame(self = 1:16, sire = 0, dam = 0)

competition <- function(d, ...)
  list(model = 'competition', pedigree = ped252, id = 'id',
       coordinates = d[, c('x', 'y')], ...)

## The default by hand, d.t1, d.t2, c.t1, c.t2
expected <- c('2 1 0.2 0.1',
              '1 8 0.1 0.8',
              '0.2 0.1 2 1',
              '0.1 0.8 1 8')

## remlf90() up to the parameter file, written by the package's own writer
## into a directory of the test: no binaries involved. Returns its lines,
## none if it was not written.
write_parameters <- function(...) {
  pardir <- tempfile('issue252-')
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

## The n lines after each '(CO)VARIANCES', by group: the effects of the group
## and the lines of its block
groups <- function(par, n) {
  at <- which(par == 'RANDOM_GROUP')
  stats::setNames(lapply(which(par == '(CO)VARIANCES'),
                         function(i) par[i + seq_len(n)]),
                  par[at + 1])
}


test_that("the default of a two-trait competition model is effect-major, trait-inner (#252)", {
  d <- d252()
  H <- unname(stats::var(d[, c('y1', 'y2')]))/2
  expect_equal(H, matrix(c(2, 1, 1, 8), 2))

  v <- default_initial_variance(d[, c('y1', 'y2')], dim = 2, cor.effect = 0.1,
                                digits = 2)
  expect_identical(unname(v), matrix(c(2,   1,   0.2, 0.1,
                                       1,   8,   0.1, 0.8,
                                       0.2, 0.1, 2,   1,
                                       0.1, 0.8, 1,   8), 4, byrow = TRUE))

  ## as written: the group of the direct (2) and competition (3) effects
  par <- write_parameters(cbind(y1, y2) ~ 1, genetic = competition(d), data = d)
  g <- groups(par, 4)
  expect_identical(names(g), '2 3')
  expect_identical(g[['2 3']], expected)
  ## the residual
  expect_identical(par[which(par == 'RANDOM_RESIDUAL VALUES') + 1:2],
                   c('2 1', '1 8'))
})

test_that("with pec, the competition group is effect-major and pec unchanged (#252)", {
  d <- d252()
  par <- write_parameters(cbind(y1, y2) ~ 1,
                          genetic = competition(d, pec = TRUE), data = d)
  g <- groups(par, 4)
  expect_identical(g[[1]], expected)
  ## pec is one effect: half the covariance of the traits
  expect_identical(groups(par, 2)[[2]], c('2 1', '1 8'))
})

test_that("a competition model restricted to one trait starts that trait's effects from its own variance (#252)", {
  ## The entries of y2 are written as 0; those of y1 are its direct and
  ## competition effects, positions 1 and 3. Read trait-major they held the
  ## covariance of the traits (1) and the variance of y2 (8).
  d <- d252()
  par <- write_parameters(cbind(y1, y2) ~ 1, genetic = competition(d),
                          traits = list(genetic = 'y1'), data = d)
  expect_identical(groups(par, 4)[[1]], c('2 0 0.2 0',
                                          '0 0 0 0',
                                          '0.2 0 2 0',
                                          '0 0 0 0'))
})

test_that("the default of a single-trait competition model is unchanged (#252)", {
  d <- d252()
  par <- write_parameters(y1 ~ 1, genetic = competition(d), data = d)
  expect_identical(groups(par, 2)[[1]], c('2 0.2', '0.2 2'))
  par <- write_parameters(y2 ~ 1, genetic = competition(d), data = d)
  expect_identical(groups(par, 2)[[1]], c('8 0.8', '0.8 8'))
})

test_that("multi-trait groups of one effect are unchanged (#252)", {
  ## A random term, an additive genetic effect, a spatial effect and a generic
  ## element: one effect each, a 2 x 2 block over the two traits
  d <- d252()
  par <- write_parameters(cbind(y1, y2) ~ 1, random = ~ blk,
                          genetic = list(model = 'add_animal',
                                         pedigree = ped252, id = 'id'),
                          spatial = list(model = 'AR',
                                         coordinates = d[, c('x', 'y')],
                                         rho = c(0.5, 0.5)),
                          generic = list(gen = list(incidence = diag(16),
                                                    covariance = diag(16))),
                          data = d)
  g <- groups(par, 2)
  expect_length(g, 4L)
  for (block in g) expect_identical(block, c('2 1', '1 8'))
})

test_that("gibbsf90() writes the same default for a two-trait competition model (#252)", {
  d <- d252()
  bin <- breedR_workdir()
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  pardir <- tempfile('issue252-gibbs-')
  dir.create(pardir)
  on.exit(unlink(pardir, recursive = TRUE), add = TRUE)
  real_write <- write.progsf90
  local_mocked_bindings(
    write.progsf90 = function(pf90, dir) {
      real_write(pf90, pardir)
      unlink(dir, recursive = TRUE)
      stop('parameter file reached')
    },
    .package = 'breedR')
  expect_error(suppressMessages(
    gibbsf90(cbind(y1, y2) ~ 1, genetic = competition(d), data = d,
             breedR.bin = bin, n_samples = 10L)),
    'parameter file reached')
  par <- readLines(file.path(pardir, 'parameters'))
  expect_identical(groups(par, 4)[[1]], expected)
})
