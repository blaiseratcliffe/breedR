### Values that are no number in the data given to renumf90(), with the programs (#334) ###
context("Fits of data with values that are no number, through renumf90() (#334)")

## 116 records of globulus: animal, site, a trait simulated from phe_X, a weight, a
## covariate. Record 60 is changed. The reference is a fit of the same data with that
## record taken out, and the number of records that the program says it read.
skip_if_not(check_renumf90(quiet = TRUE) && check_progsf90(quiet = TRUE))
dat <- subset(globulus, gg == 3)
set.seed(5)
dat$y <- round(0.5 * dat$phe_X + rnorm(nrow(dat), 10, 3), 3)
dat$site <- rep(c('s1', 's2'), length.out = nrow(dat))
dat$w <- round(runif(nrow(dat), 1, 3), 2)
dat$x <- round(rnorm(nrow(dat), 5), 2)
inputs <- breedR_workdir('in_334_')
ped <- file.path(inputs, 'p.txt')
write.table(dat[, c('self', 'dad', 'mum')], ped, quote = FALSE, row.names = FALSE, col.names = FALSE)
full <- dat[, c('self', 'site', 'y', 'w', 'x')]
as_text <- function(d) { d[] <- lapply(d, function(x) format(x, trim = TRUE)); d }

renum <- function(d, extra = NULL, ...) {
  f <- tempfile('d_', inputs, '.txt')
  write.table(d, f, quote = FALSE, row.names = FALSE, col.names = FALSE)
  renumf90(datafile = f, traits = 3, residual_variance = 10, ...,
           effects = c(list(list(pos = 2, type = 'cross', form = 'alpha'),
                            list(pos = 1, type = 'cross', form = 'alpha', random = 'animal',
                                 file = ped, covariances = 5)), extra))
}
at_60 <- function(value, column = 'y') { d <- as_text(full); d[60, column] <- value; d }
records_read <- function(m)
  as.numeric(sub('^\\s*Read +([0-9]+) +records.*$', '\\1', grep('^\\s*Read +[0-9]+ +records', m$output, value = TRUE)[1]))
variances <- function(m)
  as.numeric(m$output[grep('Genetic variance|Residual variance', m$output) + 1])
outcome <- function(expr) tryCatch({ expr; 'no error' }, error = conditionMessage)
without_60 <- remlf90_from_renum(renum(full[-60, ]))

test_that("the reference fits read all their records (#334)", {
  expect_equal(records_read(without_60), 115)
  expect_equal(records_read(remlf90_from_renum(renum(full))), 116)
})

test_that("a value that is no number in a trait, a weight or a covariate stops the call (#334)", {
  covariate <- list(list(pos = 5, type = 'cov'))
  for (v in c('abc', '1.2.3', '12,5', '12,1', 'Inf'))
    expect_match(outcome(renum(at_60(v))), paste0("record 60: '", v, "' (trait 1)"), fixed = TRUE)
  expect_match(outcome(renum(at_60('NA', 'w'), weights = 4)), "record 60: 'NA' (weight)", fixed = TRUE)
  expect_match(outcome(renum(at_60('12,5', 'x'), covariate)), "record 60: '12,5' (covariate, effect 3)", fixed = TRUE)
})

test_that("BLUPF90+ reads the accepted forms of a number as their value (#334)", {
  same <- function(a, b) expect_equal(variances(remlf90_from_renum(renum(at_60(a)))),
                                      variances(remlf90_from_renum(renum(at_60(b)))))
  same('1d1', '10')
  same('.5', '0.5')
  same('5,', '5')
})

test_that("a fit on fewer records than the data has is not returned (#334)", {
  ## a passed column that the residual variance depends on, which renumf90() does not know
  rn <- renum(at_60('NA', 'x'), fields_passed = 5)
  opts <- c('hetres_pos 4', 'hetres_pol 2.0 0.1', 'maxrounds 5')
  expect_match(outcome(remlf90_from_renum(rn, progsf90.options = opts)), 'read 59 of the 116 records')
  expect_equal(records_read(remlf90_from_renum(rn)), 116)
})

test_that("NA in the weights of a data frame stops renumf90_from_data() (#334)", {
  x <- dat[, c('self', 'site', 'y', 'w')]
  x$w[60] <- NA
  expect_match(outcome(renumf90_from_data(x, traits = 'y', fixed = 'site', weights = 'w',
                                          pedigree = dat[, c('self', 'dad', 'mum')],
                                          genetic_variance = 5, residual_variance = 10)),
               "record 60: 'NA' (weight)", fixed = TRUE)
})

test_that("with NA in a trait renf90.dat is that of a file with the code in its place (#334)", {
  two <- function(value, code) {
    d <- as_text(cbind(full, y2 = dat$phe_X, z = 'NA'))
    d$y[c(1, 60)] <- value
    d$y2[c(60, 116)] <- value
    f <- tempfile('d_', inputs, '.txt')
    write.table(d, f, quote = FALSE, row.names = FALSE, col.names = FALSE)
    rn <- renumf90(datafile = f, traits = c(3, 6), residual_variance = diag(10, 2), weights = 4,
                   fields_passed = 7, options = paste('missing', code),
                   effects = list(list(pos = c(2, 2), type = 'cross', form = 'alpha'),
                                  list(pos = c(5, 5), type = 'cov'),
                                  list(pos = c(1, 1), type = 'cross', form = 'alpha', random = 'animal',
                                       file = ped, covariances = diag(5, 2))))
    readBin(rn$data_file, 'raw', file.size(rn$data_file))
  }
  expect_identical(two('NA', -99), two('-99', -99))
  expect_identical(two('NaN', 0), two('0', 0))
})

test_that("NA in a trait gives the fit without that record (#334)", {
  for (o in list(NULL, 'missing -99')) {
    m <- remlf90_from_renum(renum(at_60('NA'), options = o))
    expect_equal(records_read(m), 116)
    expect_equal(variances(m), variances(without_60), tolerance = 1e-3)
  }
  skip_if_not(file.exists(file.path(breedR.getOption('breedR.bin'),
                                    if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+')))
  g <- gibbsf90_from_renum(renum(at_60('NA')), n_samples = 20L, thin = 1L, seed = c(1, 2))
  expect_true(any(grepl('read +116 +records', g$output)))
})
