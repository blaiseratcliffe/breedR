### Several fits from one renumf90() result, in the backend (#313) ###
context("Repeated fits from one renumf90() result (#313)")

## 116 records of globulus, a mean and an animal effect
dat <- subset(globulus, gg == 3)
wd <- breedR_workdir('renum_313_')
write.table(data.frame(dat$self, 1L, dat$phe_X), file.path(wd, 'data.txt'),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(globulus[, 1:3], file.path(wd, 'ped.txt'),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
v <- matrix(as.numeric(var(dat$phe_X) / 2))
new_renum <- function() {
  d <- tempfile('rn', wd)
  dir.create(d)
  renumf90(datafile = file.path(wd, 'data.txt'), traits = 3, residual_variance = v,
           effects = list(list(pos = 2, type = 'cross', form = 'numer'),
                          list(pos = 1, type = 'cross', form = 'alpha',
                               random = 'animal', file = file.path(wd, 'ped.txt'),
                               covariances = v)),
           dir = d)
}
rounds <- function(m) sum(grepl('In round', m$output))
## the variances that blupf90+ prints at the end
vars <- function(m) as.numeric(m$output[grep('Genetic variance|Residual variance', m$output) + 1])
gibbs <- function(rn, ...)
  gibbsf90_from_renum(rn, n_samples = 200L, burnin = 0L, thin = 1L, ...)

test_that("a second remlf90_from_renum() call equals the same call on a fresh renumf90() result", {
  rn <- new_renum()
  first <- remlf90_from_renum(rn, method = 'em', progsf90.options = 'maxrounds 2')
  second <- remlf90_from_renum(rn, method = 'ai', progsf90.options = 'maxrounds 5')
  fresh <- remlf90_from_renum(new_renum(), method = 'ai', progsf90.options = 'maxrounds 5')
  expect_identical(rounds(first), 2L)
  expect_identical(rounds(second), 5L)
  expect_false(any(grepl('EM-REML', second$output)))
  expect_length(vars(fresh), 2L)
  expect_equal(vars(second), vars(fresh))
  expect_equal(second$solutions, fresh$solutions)
  expect_false(isTRUE(all.equal(vars(second), vars(first))))
})

test_that("a second gibbsf90_from_renum() call equals the same call on a fresh renumf90() result", {
  rn <- new_renum()
  first <- gibbs(rn, prior = c(2, 50, -1, 50), seed = c(11L, 13L))
  second <- gibbs(rn, seed = c(11L, 13L))
  third <- gibbs(rn, seed = c(21L, 23L))
  expect_identical(dim(second$samples), c(200L, 2L))
  expect_identical(second$samples, gibbs(new_renum(), seed = c(11L, 13L))$samples)
  expect_identical(third$samples, gibbs(new_renum(), seed = c(21L, 23L))$samples)
  expect_false(identical(second$samples, first$samples))
  expect_false(identical(third$samples, second$samples))
})

test_that("the calls after a gibbsf90_from_renum() call stopped by its prior run as on a fresh renumf90() result", {
  rn <- new_renum()
  seed <- c(3L, 4L)
  ## two numbers, where one random effect and the residual need four
  expect_error(gibbs(rn, prior = c(2, 5), seed = seed), 'wrong number of parameters')
  corrected <- try(gibbs(rn, prior = c(2, 5, -1, 5), seed = seed), silent = TRUE)
  plain <- try(gibbs(rn, seed = seed), silent = TRUE)
  expect_false(inherits(corrected, 'try-error'))
  expect_false(inherits(plain, 'try-error'))
  fresh_corrected <- gibbs(new_renum(), prior = c(2, 5, -1, 5), seed = seed)
  fresh_plain <- gibbs(new_renum(), seed = seed)
  expect_identical(dim(fresh_plain$samples), c(200L, 2L))
  expect_false(identical(fresh_corrected$samples, fresh_plain$samples))
  same <- function(x, y)
    !inherits(x, 'try-error') && identical(x$samples, y$samples) &&
      identical(x$solutions, y$solutions)
  expect_true(same(corrected, fresh_corrected))
  expect_true(same(plain, fresh_plain))
})

unlink(wd, recursive = TRUE)
