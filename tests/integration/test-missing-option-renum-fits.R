### NA in the traits and the option 'missing' in fits of data prepared by RENUMF90 (#339) ###
context("Fits with NA in the traits and the option 'missing', through renumf90_from_data() (#339)")

## 116 records of globulus: animal, site and two traits simulated from phe_X, which
## are strictly positive. The references are fits of the same data with the code
## written in the data frame, where there is no NA, or with the records removed.
skip_if_not(check_renumf90(quiet = TRUE) && check_progsf90(quiet = TRUE))
dat <- subset(globulus, gg == 3)
set.seed(5)
dat$y1 <- round(0.5 * dat$phe_X + rnorm(nrow(dat), 10, 3), 3)
dat$y2 <- round(0.3 * dat$phe_X + rnorm(nrow(dat), 20, 3), 3)
dat$site <- rep(c('s1', 's2'), length.out = nrow(dat))
rows <- c(1, 30, 60, 90)

at <- function(column, rows, value, d = dat) { d[[column]][rows] <- value; d }
renum <- function(d, options = NULL, traits = 'y1') {
  k <- length(traits)
  renumf90_from_data(d, traits = traits, fixed = 'site', pedigree = dat[, c('self', 'dad', 'mum')],
                     genetic_variance = diag(5, k), residual_variance = diag(10, k), options = options)
}
logl <- function(output)
  as.numeric(sub(' *:.*', '', sub('.*-2logL *= *', '', utils::tail(grep('-2logL', output, value = TRUE), 1))))
variances <- function(m)
  as.numeric(m$output[grep('Genetic variance|Residual variance', m$output) + 1])
all_missing <- function(output)
  as.integer(sub('.*line= *', '', grep('All traits are missing.*line=', output, value = TRUE)))
same_fit <- function(m, ref) {
  expect_equal(logl(m$output), logl(ref$output), tolerance = 1e-10)
  expect_equal(m$solutions, ref$solutions, tolerance = 1e-8)
}
outcome <- function(expr) tryCatch({ expr; 'no error' }, error = conditionMessage)

test_that("NA in a trait is missing under the code of the option (#339)", {
  removed <- remlf90_from_renum(renum(dat[-rows, ]))
  for (o in c('missing -99', 'missing -100000')) {
    code <- as.numeric(sub('missing ', '', o))
    m <- remlf90_from_renum(renum(at('y1', rows, NA), o))
    expect_equal(all_missing(m$output), rows)
    same_fit(m, remlf90_from_renum(renum(at('y1', rows, code), o)))
    expect_equal(variances(m), variances(removed), tolerance = 1e-3)
  }
})

test_that("NA beside responses that hold the code are missing too (#339)", {
  mixed <- at('y1', rows[1:2], NA, at('y1', rows[3:4], -99))
  same_fit(remlf90_from_renum(renum(mixed, 'missing -99')),
           remlf90_from_renum(renum(at('y1', rows, -99), 'missing -99')))
})

test_that("with two traits NA in one of them is missing in that one (#339)", {
  two <- c('y1', 'y2')
  data_with <- function(value) at('y1', c(1, 60), value, at('y2', c(60, 116), value))
  fit <- function(d) remlf90_from_renum(renum(d, 'missing -99', two), progsf90.options = 'maxrounds 8')
  m <- fit(data_with(NA))
  expect_equal(all_missing(m$output), 60)
  same_fit(m, fit(data_with(-99)))
})

test_that("gibbsf90_from_renum() takes the same records for missing (#339)", {
  skip_if_not(file.exists(file.path(breedR.getOption('breedR.bin'),
                                    if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+')))
  fit <- function(value) gibbsf90_from_renum(renum(at('y1', rows, value), 'missing -99'),
                                             n_samples = 20L, thin = 1L, seed = c(1, 2))
  g <- fit(NA)
  expect_length(all_missing(g$output), length(rows))      # it prints the last line of the data for each
  expect_equal(g$samples, fit(-99)$samples)
})

test_that("the option given only to the fit stops it when there are NA (#339)", {
  expect_match(outcome(remlf90_from_renum(renum(at('y1', rows, NA)), progsf90.options = 'missing -99')),
               'would make them observations')
  ## RENUMF90 has removed the records
  m <- remlf90_from_renum(renum(at('y1', rows, NA), 'remove_all_missing'), progsf90.options = 'missing -99')
  expect_equal(variances(m), variances(remlf90_from_renum(renum(dat[-rows, ]))), tolerance = 1e-3)
})

## The version 1.01 of validationf90 stops, on Windows, after both fits (see the README);
## the partial fit is judged by its files.
test_that("the partial fit of validate_prediction() is that of the data without the phenotypes (#339)", {
  ## column: that of the animals in renf90.dat, after the traits and the site
  partial <- function(rn, column, ...) {
    animals <- utils::read.table(rn$data_file)[rows, column]
    try(suppressWarnings(suppressMessages(validate_prediction(rn, animals, ...))), silent = TRUE)
    dir <- file.path(rn$dir, 'validation_partial')
    list(output = readLines(file.path(dir, 'blupf90.out')),
         solutions = utils::read.table(file.path(dir, 'solutions'), skip = 1))
  }
  same <- function(p, ref) {
    expect_equal(logl(p$output), logl(ref$output), tolerance = 1e-10)
    expect_equal(p$solutions[[4]], ref$solutions$solution, tolerance = 1e-8)
  }
  ## without an option the code is 0, as before; with it, in the data preparation or at the fit
  ref <- remlf90_from_renum(renum(at('y1', rows, 0)))
  for (o in list(list(NULL, NULL), list('missing -99', NULL), list(NULL, 'missing -99'))) {
    p <- partial(renum(dat, o[[1]]), 3, progsf90.options = o[[2]])
    expect_equal(all_missing(p$output), rows)
    same(p, ref)
  }
  two <- c('y1', 'y2')
  p <- partial(renum(dat, 'missing -99', two), 4, trait = 2L, progsf90.options = 'maxrounds 8')
  same(p, remlf90_from_renum(renum(at('y2', rows, -99), 'missing -99', two), progsf90.options = 'maxrounds 8'))
})
