### Fits from several renumf90() results, in the backend (#326) ###
context("Each renumf90() result is fitted to its own files (#326)")

## 116 records of globulus and a second trait with the same starting variances.
## Every fit is compared with the same fit in a folder that only it has used.
dat <- subset(globulus, gg == 3)
set.seed(5)
dat$y2 <- round(0.5 * dat$phe_X + rnorm(nrow(dat), 10, 3), 3)
dat$site <- rep(c('s1', 's2'), length.out = nrow(dat))
wd <- breedR_workdir('renum_326_')
own_dir <- function() {
  d <- tempfile('own', wd)
  dir.create(d)
  d
}
renum_of <- function(trait, data = dat, ...)
  renumf90_from_data(data, traits = trait, fixed = 'site',
                     pedigree = data[, c('self', 'dad', 'mum')],
                     genetic_variance = 5, residual_variance = 10, ...)
reml <- function(rn) remlf90_from_renum(rn, progsf90.options = 'maxrounds 5')
gibbs <- function(rn) gibbsf90_from_renum(rn, n_samples = 50L, thin = 1L, seed = c(3L, 4L))
vars <- function(m) as.numeric(m$output[grep('Genetic variance|Residual variance', m$output) + 1])

test_that("a result fitted after another call without 'dir' equals its fit in a folder of its own", {
  r1 <- renum_of('phe_X')
  r2 <- renum_of('y2')
  expect_identical(r1$par_content, r2$par_content)
  fresh1 <- reml(renum_of('phe_X', dir = own_dir()))
  fresh2 <- reml(renum_of('y2', dir = own_dir()))
  expect_length(vars(fresh1), 2L)
  expect_false(isTRUE(all.equal(vars(fresh1), vars(fresh2))))
  m1 <- reml(r1)
  expect_equal(vars(m1), vars(fresh1))
  expect_equal(m1$solutions, fresh1$solutions)
  expect_equal(vars(reml(r2)), vars(fresh2))
  expect_identical(gibbs(r1)$samples, gibbs(renum_of('phe_X', dir = own_dir()))$samples)
  unlink(setdiff(c(r1$dir, r2$dir), tempdir()), recursive = TRUE)
})

test_that("a result whose 'dir' was given to another call is refused, and the other is fitted", {
  d <- own_dir()
  r1 <- renum_of('phe_X', dir = d)
  r2 <- renum_of('y2', dir = d)
  expect_error(reml(r1), "'renf90.dat'", fixed = TRUE)
  expect_error(gibbs(r1), "'renf90.dat'", fixed = TRUE)
  expect_equal(vars(reml(r2)), vars(reml(renum_of('y2', dir = own_dir()))))
})

test_that("a result whose SNP file was used for other trees is refused", {
  set.seed(9)
  genotypes <- matrix(rbinom(nrow(dat) * 200, 2, 0.4), nrow(dat))
  snp_file <- function() {
    f <- file.path(own_dir(), 'geno.txt')
    writeLines(paste(formatC(dat$self, width = 6),
                     apply(genotypes, 1, paste, collapse = '')), f)
    f
  }
  snp <- snp_file()
  r1 <- renum_of('phe_X', dir = own_dir(), snp_file = snp)
  expect_equal(vars(reml(r1)),
               vars(reml(renum_of('phe_X', dir = own_dir(), snp_file = snp_file()))))
  renum_of('phe_X', dat[30:116, ], dir = own_dir(), snp_file = snp)
  expect_error(reml(r1), 'geno.txt_XrefID', fixed = TRUE)
})

test_that("a two-trait model with a pedigree file for each trait has both checked", {
  src <- own_dir()
  at <- function(f) file.path(src, f)
  put <- function(x, f)
    write.table(x, at(f), quote = FALSE, row.names = FALSE, col.names = FALSE)
  put(dat[, c('self', 'phe_X', 'y2')], 'data.txt')
  ped <- dat[, c('self', 'dad', 'mum')]
  put(transform(ped, mum = 0), 'founders.txt')
  put(ped, 'mothers.txt')
  ## the same trees and mothers, joined otherwise: the same parameter lines
  put(transform(ped, mum = rev(mum)), 'other.txt')
  animal <- function(pos, file, v)
    list(pos = pos, type = 'cross', form = 'alpha', random = 'animal', file = at(file),
         covariances = diag(v))
  two <- function(d, second)
    renumf90(datafile = at('data.txt'), traits = 2:3, residual_variance = diag(10, 2), dir = d,
             effects = list(animal(c(1, 0), 'founders.txt', c(5, 0)),
                            animal(c(0, 1), second, c(0, 5))))
  d <- own_dir()
  r1 <- two(d, 'mothers.txt')
  expect_identical(basename(r1$ped_files), c('renadd01.ped', 'renadd02.ped'))
  expect_equal(reml(r1)$solutions, reml(two(own_dir(), 'mothers.txt'))$solutions)
  expect_identical(two(d, 'other.txt')$par_content, r1$par_content)
  expect_error(reml(r1), "'renadd02.ped'", fixed = TRUE)
})

test_that("an input file given by name only, without 'dir', is an error", {
  expect_error(renum_of('phe_X', snp_file = 'no_such_geno_326.txt'),
               'SNP file is not found. file=no_such_geno_326.txt', fixed = TRUE)
})

unlink(wd, recursive = TRUE)
