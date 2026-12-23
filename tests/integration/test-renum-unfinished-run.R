### renumf90() when the real RENUMF90 stops, and when it finishes (#329) ###
context("RENUMF90 runs that stop at a record (#329)")

## 116 records of globulus: animal, site and two traits
dat <- subset(globulus, gg == 3)
set.seed(5)
dat$y2 <- round(0.5 * dat$phe_X + rnorm(nrow(dat), 10, 3), 3)
dat$site <- rep(c('s1', 's2'), length.out = nrow(dat))
ped <- dat[, c('self', 'dad', 'mum')]
wd <- breedR_workdir('renum_329_')
own_dir <- function() {
  d <- tempfile('own', wd)
  dir.create(d)
  d
}
at <- function(f) file.path(wd, f)
put <- function(x, f)
  write.table(x, at(f), quote = FALSE, row.names = FALSE, col.names = FALSE)
put(dat[, c('self', 'site', 'phe_X', 'y2')], 'd.txt')
put(ped, 'p.txt')
records <- readLines(at('d.txt'))
n <- length(records)
## Record i without the traits
for (i in c(1, 60, n))
  writeLines(replace(records, i, sub('^(\\S+ \\S+) .*', '\\1', records[i])),
             at(paste0('short', i, '.txt')))
genotypes <- function(f) {
  set.seed(9)
  g <- matrix(rbinom(n * 200, 2, 0.4), n)
  writeLines(paste(formatC(dat$self, width = 6), apply(g, 1, paste, collapse = '')), at(f))
  at(f)
}
animal <- function(pos, v) list(pos = pos, type = 'cross', form = 'alpha', random = 'animal',
                                file = at('p.txt'), covariances = v)
call_on <- function(datafile, trait, dir = own_dir(), ...)
  renumf90(datafile = at(datafile), traits = trait, residual_variance = 10, dir = dir,
           effects = list(list(pos = 2, type = 'cross', form = 'alpha'), animal(1, 5)), ...)
vars <- function(m) as.numeric(m$output[grep('Genetic variance|Residual variance', m$output) + 1])
rows <- function(d) length(readLines(file.path(d, 'renf90.dat')))
no_end <- 'RENUMF90 stopped before the end of its run'

test_that("renumf90() stops at a column that does not exist", {
  d <- own_dir()
  expect_error(call_on('d.txt', 99, d), 'number of fields of input file 99 4', fixed = TRUE)
  expect_identical(rows(d), 0L)
  expect_error(call_on('d.txt', 4, weights = 99), no_end, fixed = TRUE)
  expect_error(call_on('d.txt', 4, fields_passed = 99), no_end, fixed = TRUE)
})

test_that("renumf90() stops at a record that is too short", {
  for (i in c(1L, 60L, n)) {
    d <- own_dir()
    expect_error(call_on(paste0('short', i, '.txt'), 4, d), paste0('\\* at +', i, ' -th record$'))
    expect_identical(rows(d), i - 1L)
  }
  expect_error(call_on('short60.txt', 4, snp_file = genotypes('g1.txt')), '\\* at +60 -th record$')
})

test_that("renumf90_from_data() stops at a row with an empty string in a factor", {
  from_data <- function(x) renumf90_from_data(x, 'y2', fixed = 'site', pedigree = ped, dir = own_dir(),
                                              genetic_variance = 5, residual_variance = 10)
  expect_error(from_data(transform(dat, site = replace(site, 60, ''))), '\\* at +60 -th record$')
  expect_identical(rows(from_data(dat)$dir), n)
})

test_that("a stopped call in a used 'dir' leaves the earlier result fitted to its own data, or refused", {
  d <- own_dir()
  r1 <- call_on('d.txt', 3, d)
  own <- vars(remlf90_from_renum(r1))
  expect_length(own, 2)
  par <- readLines(file.path(d, 'renf90.par'))
  expect_error(call_on('d.txt', 99, d), no_end, fixed = TRUE)
  expect_identical(readLines(file.path(d, 'renf90.par')), par)
  ## a stop at the first record leaves renf90.dat alone
  expect_equal(vars(remlf90_from_renum(r1)), own)
  expect_error(call_on('short60.txt', 4, d), no_end, fixed = TRUE)
  expect_error(remlf90_from_renum(r1), "'renf90.dat'", fixed = TRUE)
})

test_that("finished runs of several models return a result with every record", {
  two <- function(...) renumf90(datafile = at('d.txt'), traits = 3:4, residual_variance = diag(10, 2),
                                effects = list(animal(c(1, 1), diag(5, 2))), dir = own_dir(), ...)
  r <- call_on('d.txt', 4)
  own_par <- at('mine.par')
  file.copy(file.path(r$dir, 'renumf90.par'), own_par)
  done <- list(r, two(), two(options = c('missing -999', 'msglev 0')),
               call_on('d.txt', 4, snp_file = genotypes('g2.txt')),
               call_on('d.txt', 4, inbreeding = 'no-inbreeding', ped_depth = 0),
               renumf90(parfile = own_par, dir = own_dir()))
  for (x in done) expect_identical(rows(x$dir), n)
  ## a record in another encoding is echoed on the screen
  con <- file(at('latin1.txt'), 'wb')
  fields <- strsplit(records[1], ' ')[[1]]
  fields[2] <- paste0('s', rawToChar(as.raw(0xe9)))
  writeLines(replace(records, 1, paste(fields, collapse = ' ')), con, useBytes = TRUE)
  close(con)
  expect_silent(r <- call_on('latin1.txt', 4))
  expect_identical(rows(r$dir), n)
})

unlink(wd, recursive = TRUE)
