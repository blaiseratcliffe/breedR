### Default starting variances and responses that count as missing, in gibbsf90() and renumf90_from_data() (#340, #349) ###
context("Default starting variances leave out the responses that count as missing (#340, #349)")

## No program is run. The parameter file is written by the package, and read where the
## program would start: gibbsf90() is stopped by its writer (an empty file stands for
## gibbsf90+, which gibbsf90() only looks for), renumf90_from_data() where it would run
## RENUMF90. Expected values are var() of the observed responses.
stop_with <- function(dir, name)
  stop(structure(class = c('written', 'error', 'condition'),
                 list(message = 'written', call = NULL, par = readLines(file.path(dir, name)))))
gibbs_par <- function(...) {
  bin <- breedR_workdir('bin_340_')
  on.exit(unlink(bin, recursive = TRUE))
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'))
  real_write <- write.progsf90
  local_mocked_bindings(write.progsf90 = function(pf90, dir) {
    real_write(pf90, dir)
    stop_with(dir, 'parameters')
  }, .package = 'breedR')
  tryCatch(suppressMessages(gibbsf90(..., breedR.bin = bin, n_samples = 10L)), written = function(e) e$par)
}
renum_par <- function(...) {
  local_mocked_bindings(check_renumf90 = function(...) TRUE,
                        run_renumf90 = function(dir, bin_path, par_name) stop_with(dir, par_name),
                        .package = 'breedR')
  tryCatch(renumf90_from_data(...), written = function(e) e$par)
}
## The k x k matrices after each line `key`, as numbers
matrices <- function(par, key, k = 1L)
  lapply(which(par == key), function(l) unname(as.matrix(utils::read.table(text = par[l + seq_len(k)]))))
no_option <- function(par) par[!grepl('^OPTION missing', par)]

d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))   # 208 records, all observed, no zero
i <- c(3, 7, 11, 15, 20, 25)
j <- 30:60
d$y2 <- round(100 + 3 * d$phe_X + rep(c(8, -12, 15, -3), 52), 2)
ped <- globulus[, c('self', 'dad', 'mum')]
coded <- function(value, column = 'phe_X', rows = i, x = d) { x[[column]][rows] <- value; x }
## The variance of phe_X as it is in the data, and without the rows i
all_of <- function(x) stats::var(x$phe_X)
without_i <- stats::var(d$phe_X[-i])

## The forms of the option, with the code that the programs take
forms <- list(list('missing -99', -99), list('missing -9999', -9999), list('missing -99.0', -99),
              list('missing -9.9e1', -99), list(c('missing -77', 'missing -99'), -77),
              list(c('sol se', 'missing -99'), -99), list('sol se\nOPTION missing -99', -99),
              list('missing 0', 0), list('missing', 0))
## Options with which -99 is no code (the last one cannot be read)
no_code <- list(NULL, 'missing\t-99', 'se_covar_function missing_h2 G_2_2_1_1', 'missing -77',
                c('missing -77', 'missing -99'), 'missing 2*5')

## gibbsf90(): half the variance, with two significant digits
half <- function(v) signif(v / 2, 2)
gibbs_starts <- function(data, opt = NULL, ...) {
  par <- gibbs_par(phe_X ~ gg, random = ~ bl, data = data, progsf90.options = opt, ...)
  unlist(c(matrices(par, 'RANDOM_RESIDUAL VALUES'), matrices(par, '(CO)VARIANCES')))
}

test_that("gibbsf90() starts from the variance of the responses that are not coded (#340)", {
  for (f in forms)
    expect_equal(gibbs_starts(coded(f[[2]]), f[[1]]), rep(half(without_i), 2), info = toString(f[[1]]))
  ## every component of the model; categorical traits too
  expect_equal(gibbs_starts(coded(-99), 'missing -99', cat = 0,
                            genetic = list(model = 'add_animal', pedigree = ped, id = 'self'),
                            spatial = list(model = 'blocks', coord = d[, c('x', 'y')], id = 'bl'),
                            generic = list(u = list(incidence = model.matrix(~ 0 + bl, d), covariance = diag(3)))),
               rep(half(without_i), 5))
  d$k <- 1 + (d$phe_X > stats::median(d$phe_X))
  par <- gibbs_par(k ~ gg, random = ~ bl, data = coded(-99, 'k', x = d), cat = 2, progsf90.options = 'missing -99')
  expect_equal(c(matrices(par, '(CO)VARIANCES')[[1]]), half(stats::var(d$k[-i])))
})

test_that("gibbsf90() writes the parameter file of the same data with NA, for one and two traits (#340)", {
  same_as_na <- function(f, data_with, ...)
    expect_identical(no_option(gibbs_par(f, random = ~ bl, data = data_with(-9999), progsf90.options = 'missing -9999', ...)),
                     gibbs_par(f, random = ~ bl, data = data_with(NA), ...))
  same_as_na(phe_X ~ gg, coded)
  ## where the initial variances are the scale of the prior, or the values held
  same_as_na(phe_X ~ gg, coded, prior = c(2, 5, -1, 5))
  same_as_na(phe_X ~ gg, coded, fixed_var = 'mean')
  two <- function(value) coded(value, 'y2', j, coded(value))
  same_as_na(cbind(phe_X, y2) ~ gg, two)
  ## with records of both traits, from those
  par <- gibbs_par(cbind(phe_X, y2) ~ gg, random = ~ bl, data = two(-9999), progsf90.options = 'missing -9999')
  expect_equal(diag(matrices(par, 'RANDOM_RESIDUAL VALUES', 2L)[[1]]),
               half(c(stats::var(d$phe_X[-c(i, j)]), stats::var(d$y2[-c(i, j)]))))
})

test_that("gibbsf90() treats traits that the codes keep apart as those that NA keeps apart (#340)", {
  first <- d$bl == levels(d$bl)[1]
  apart <- coded(-99, 'y2', first, coded(-99, 'phe_X', !first))
  fit <- function(...) gibbs_par(cbind(phe_X, y2) ~ 1, random = ~ bl, data = apart, progsf90.options = 'missing -99', ...)
  par <- fit()
  by_hand <- diag(half(c(stats::var(d$phe_X[first]), stats::var(d$y2[!first]))))
  expect_equal(matrices(par, 'RANDOM_RESIDUAL VALUES', 2L)[[1]], by_hand)
  expect_equal(matrices(par, '(CO)VARIANCES', 2L)[[1]], by_hand)
  ## covariances given by the user are kept, with the two warnings
  V <- matrix(c(5, 1, 1, 20), 2)
  classes <- character()
  par <- withCallingHandlers(fit(var.ini = list(bl = V, residuals = V)), warning = function(w) {
    classes <<- c(classes, class(w)[1])
    invokeRestart('muffleWarning')
  })
  expect_identical(classes, c('breedR_unestimable_residual', 'breedR_unestimable_covariance'))
  expect_equal(matrices(par, '(CO)VARIANCES', 2L)[[1]], V)
})

test_that("gibbsf90() stops with coded responses where it stops with NA (#340)", {
  few <- function(value) coded(value, rows = -1)
  for (x in list(list(few(NA), NULL), list(few(-99), 'missing -99')))
    expect_error(gibbs_starts(x[[1]], x[[2]]), 'fewer than two observations')
  flat <- coded(12.5, rows = -i)
  for (x in list(list(coded(NA, x = flat), NULL), list(coded(-99, x = flat), 'missing -99')))
    expect_error(gibbs_starts(x[[1]], x[[2]]), 'Trait 1 is constant')
})

test_that("gibbsf90() counts the responses that are not the code of its option, and zeros without one (#340)", {
  for (o in no_code)
    expect_equal(gibbs_starts(coded(-99), o), rep(half(all_of(coded(-99))), 2), info = toString(o))
  for (o in list(NULL, 'missing -99'))
    expect_equal(gibbs_starts(coded(0), o), rep(half(all_of(coded(0))), 2), info = toString(o))
  ## starting variances given
  expect_equal(gibbs_starts(coded(-99), 'missing -99', var.ini = list(bl = 1, residuals = 7)), c(7, 1))
})

renum_starts <- function(data, opt = NULL, traits = 'phe_X', ...)
  renum_par(data, traits = traits, fixed = 'gg', random = 'bl', pedigree = ped, options = opt, ...)
## residual, genetic and bl: two thirds, a third and a tenth of the variance
expect_shares <- function(par, v, info = NULL) {
  k <- length(v)
  expect_equal(matrices(par, 'RESIDUAL_VARIANCE', k), list(diag(v * 2 / 3, k)), info = info)
  expect_equal(matrices(par, '(CO)VARIANCES', k), list(diag(v / 3, k), diag(v / 10, k)), info = info)
}

test_that("renumf90_from_data() starts from the variance of the responses that are not coded (#349)", {
  for (f in forms)
    expect_shares(renum_starts(coded(f[[2]]), f[[1]]), without_i, toString(f[[1]]))
  ## beside NA
  expect_shares(renum_starts(coded(NA, rows = i[1:2], x = coded(-9999)), 'missing -9999'), without_i)
  ## each trait has its own
  expect_shares(renum_starts(coded(-9999, 'y2', j, coded(-9999)), 'missing -9999', c('phe_X', 'y2')),
                c(without_i, stats::var(d$y2[-j])))
})

test_that("without the option renumf90_from_data() leaves out the zeros, which are missing then (#349)", {
  expect_shares(renum_starts(coded(0)), without_i)
  expect_identical(renum_starts(coded(0)), renum_starts(coded(NA)))
  ## beside NA
  expect_shares(renum_starts(coded(NA, rows = i[1:2], x = coded(0))), without_i)
  ## each trait has its own
  two <- c('phe_X', 'y2')
  par <- renum_starts(coded(0, 'y2', j, coded(0)), traits = two)
  expect_shares(par, c(without_i, stats::var(d$y2[-j])))
  expect_identical(par, renum_starts(coded(NA, 'y2', j, coded(NA)), traits = two))
})

## The file with the shares of the variances v given by hand
given <- function(data, v, ...) {
  k <- length(v)
  renum_starts(data, ..., residual_variance = diag(v * 2 / 3, k), genetic_variance = diag(v / 3, k),
               random_variance = list(bl = diag(v / 10, k)))
}
no_yes <- coded(as.numeric(d$phe_X > stats::median(d$phe_X)), rows = TRUE)

test_that("without the option renumf90_from_data() counts the zeros of a trait that does not vary without them (#349)", {
  single <- coded(1, rows = 7, x = coded(0, rows = TRUE))
  ## equal as they are written, although not for var()
  written <- coded(ifelse(no_yes$phe_X == 0, 0, rep(c(0.3, 0.1 + 0.2), 104)), rows = TRUE)
  expect_gt(stats::var(written$phe_X[written$phe_X > 0]), 0)
  for (x in list(no_yes, single, written, coded(0, rows = TRUE))) {
    par <- renum_starts(x)
    expect_shares(par, all_of(x))
    expect_identical(par, given(x, all_of(x)))
  }
  ## beside NA
  x <- coded(NA, x = no_yes)
  expect_shares(renum_starts(x), stats::var(x$phe_X[-i]))
  ## beside a trait that varies, whose own zeros are left out
  two <- coded(0, 'y2', j, no_yes)
  v <- c(all_of(no_yes), stats::var(d$y2[-j]))
  par <- renum_starts(two, traits = c('phe_X', 'y2'))
  expect_shares(par, v)
  expect_identical(par, given(two, v, traits = c('phe_X', 'y2')))
})

test_that("with code 0 in the option the zeros of such a trait are missing, as NA (#349)", {
  as_na <- coded(NA, rows = no_yes$phe_X == 0, x = no_yes)
  for (o in c('missing 0', 'missing'))
    expect_identical(no_option(renum_starts(no_yes, o)), renum_starts(as_na), info = o)
})

test_that("with another code renumf90_from_data() counts the zeros, which are observations then (#349)", {
  expect_shares(renum_starts(coded(0), 'missing -99'), all_of(coded(0)))
  both <- coded(-99, rows = j, x = coded(0))
  expect_shares(renum_starts(both, 'missing -99'), stats::var(coded(0)$phe_X[-j]))
})

test_that("the start of renumf90_from_data() for traits of other types (#349)", {
  whole <- d
  whole$phe_X <- as.integer(round(d$phe_X))
  expect_shares(renum_starts(coded(-99L, x = whole), 'missing -99'), stats::var(whole$phe_X[-i]))
  ## a class that refuses to be compared with plain numbers, as 'units' does
  registerS3method('Ops', 'no_plain_349', function(e1, e2) stop('no plain numbers'))
  classed <- coded(-99)
  class(classed$phe_X) <- 'no_plain_349'
  expect_error(classed$phe_X == -99, 'no plain numbers')
  expect_shares(renum_starts(classed, 'missing -99'), without_i)
  ## a matrix of two columns is still refused: its second column would be read as y2
  d$two <- cbind(d$phe_X, 1000 + d$phe_X)
  for (o in list(NULL, 'missing -99'))
    expect_error(renum_starts(d, o, c('two', 'y2')), 'length 1', info = toString(o))
})

test_that("renumf90_from_data() writes the start of the data with NA when little is observed (#349)", {
  for (rows in list(-1, -(1:2))) for (flat in c(FALSE, TRUE)) {
    x <- if (flat) coded(12.5, rows = seq_len(nrow(d))) else d
    with_na <- renum_starts(coded(NA, rows = rows, x = x))
    for (code in c(-99, 0))
      expect_identical(no_option(renum_starts(coded(code, rows = rows, x = x), paste('missing', code))), with_na)
  }
})

test_that("renumf90_from_data() counts the responses that are not the code, and keeps variances given (#349)", {
  for (o in no_code)
    expect_shares(renum_starts(coded(-99), o), all_of(coded(-99)), toString(o))
  ## zeros too, under a code that cannot be read
  expect_shares(renum_starts(coded(0), 'missing 2*5'), all_of(coded(0)))
  for (x in list(list(coded(-99), 'missing -99'), list(coded(0), NULL))) {
    par <- renum_starts(x[[1]], x[[2]], residual_variance = 7, genetic_variance = 3, random_variance = list(bl = 1))
    expect_equal(unlist(c(matrices(par, 'RESIDUAL_VARIANCE'), matrices(par, '(CO)VARIANCES'))), c(7, 3, 1))
  }
})
