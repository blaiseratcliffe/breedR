### NA in the traits and the option 'missing' in data prepared by RENUMF90 (#339) ###
context("NA in the traits and the option 'missing', through renumf90_from_data() (#339)")

## No program is run: base::system2() is mocked. The stand-in for RENUMF90 does what
## RENUMF90 1.169 does with these inputs: it copies the traits, numbers the levels of
## the effects, passes the OPTION lines on as they are and, under the option
## remove_all_missing, leaves out the records in which every trait is, as a number,
## the code of the first option 'missing'; the text NA is none.
first_code <- function(par) {
  x <- grep('^OPTION missing ', unlist(strsplit(par, '\n')), value = TRUE)
  if (length(x)) trunc(as.numeric(strsplit(x[1L], ' ')[[1]][3L])) else 0
}
fake_renumf90 <- function(par) {
  after <- function(key) par[which(par == key) + 1L]
  d <- do.call(rbind, strsplit(readLines(after('DATAFILE')), ' '))
  tr <- as.integer(strsplit(after('TRAITS'), ' ')[[1]])
  k <- length(tr)
  eff <- vapply(strsplit(par[which(par == 'EFFECT') + 1L], ' '), function(e) as.integer(e[1L]), 1L)
  if ('OPTION remove_all_missing' %in% par) {
    coded <- suppressWarnings(matrix(as.numeric(d[, tr]) == first_code(par), ncol = k))
    d <- d[!(rowSums(coded) %in% k), , drop = FALSE]
  }
  levels <- vapply(eff, function(j) match(d[, j], unique(d[, j])), integer(nrow(d)))
  at <- function(j) paste(rep(j, k), collapse = ' ')
  file.copy(after('FILE'), 'renadd02.ped')
  writeLines(c(
    'DATAFILE', ' renf90.dat', 'NUMBER_OF_TRAITS', paste('  ', k),
    'NUMBER_OF_EFFECTS', paste('  ', length(eff)),
    'OBSERVATION(S)', paste('  ', paste(seq_len(k), collapse = ' ')), 'WEIGHT(S)', ' ',
    'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]',
    paste0(' ', vapply(k + seq_along(eff), at, ''), '    8 cross '),
    'RANDOM_RESIDUAL VALUES', '   10.000    ', ' RANDOM_GROUP', '     2',
    ' RANDOM_TYPE', ' add_an_upginb', ' FILE', 'renadd02.ped      ', '(CO)VARIANCES',
    '   5.0000    ', unlist(strsplit(grep('^OPTION', par, value = TRUE), '\n'))), 'renf90.par')
  utils::write.table(cbind(d[, tr, drop = FALSE], levels), 'renf90.dat',
                     quote = FALSE, row.names = FALSE, col.names = FALSE)
  '* END  job     Wall time: 12-23-2026'
}
## The stand-in for BLUPF90+ and GIBBSF90+ says how many records it read
fake_fit <- function(word) {
  writeLines(c('trait/effect level  solution          s.e.', '   1   1         1          1.5   0.5'), 'solutions')
  c(sprintf('%s %d records in .28 s,  9 nonzeroes', word, length(readLines('renf90.dat'))), ' *** End program ***')
}
with_stand_ins <- function(call) {
  bin <- breedR_workdir('bin_339_')
  exe <- if (breedR.os.type() == 'windows') '.exe' else ''
  renum <- renumf90_file(breedR.os.type())
  reml <- progsf90_files(breedR.os.type())
  file.create(file.path(bin, c(renum, reml, paste0(c('gibbsf90+', 'validationf90'), exe))))
  old <- breedR.getOption('breedR.bin')
  breedR.setOption('breedR.bin', bin)
  on.exit({
    breedR.setOption('breedR.bin', old)
    unlink(bin, recursive = TRUE)
  })
  real_system2 <- base::system2
  local_mocked_bindings(
    system2 = function(command, args = character(), ..., input = NULL) {
      program <- basename(command)
      if (program == renum) return(fake_renumf90(readLines(input)))
      if (program %in% reml) return(fake_fit('Read'))
      if (program == paste0('gibbsf90+', exe)) return(fake_fit('read'))
      if (program == paste0('validationf90', exe)) return('accuracy 0.5')
      real_system2(command, args, ..., input = input)
    }, .package = 'base')
  tryCatch(suppressMessages(call), error = conditionMessage)
}
outcome <- function(call) if (is.character(x <- with_stand_ins(call))) x else 'no error'

dat <- data.frame(id = 1:8, site = rep(c('a', 'b'), 4), y1 = 10.5 + 1:8, y2 = 20.5 + 1:8)
prepare <- function(d, options = NULL, traits = 'y1') {
  k <- length(traits)
  with_stand_ins(renumf90_from_data(d, traits = traits, fixed = 'site', options = options,
                                    pedigree = data.frame(id = 1:8, sire = 0, dam = 0),
                                    genetic_variance = diag(5, k), residual_variance = diag(10, k)))
}
with_na <- function(rows1, rows2 = integer(0), value = NA) {
  d <- dat
  d$y1[rows1] <- value
  d$y2[rows2] <- value
  d
}
## Columns of a data file, as numbers: the traits, the level of site and the animal
columns <- function(rn, folder = '.') {
  f <- file.path(rn$dir, folder, 'renf90.dat')
  unname(as.matrix(utils::read.table(f, na.strings = character(0))))
}
by_hand <- function(y) unname(cbind(as.matrix(y), rep(1:2, 4), 1:8))
## The files as text, and the code for NA; or the message, if the call stopped
result_of <- function(rn) {
  if (is.character(rn)) return(rn)
  files <- c('data_from_r.txt', 'renumf90.par', 'renf90.par', 'renf90.dat')
  c(lapply(files, function(f) readLines(file.path(rn$dir, f))), list(rn$na_code))
}

test_that("NA in a trait is written as the code of the option 'missing' (#339)", {
  ## the forms that the programs read, with the code that they take
  forms <- list(list('missing -99', -99), list('missing -99.0', -99), list('missing -9.9e1', -99),
                list('missing 77', 77), list('missing -100000', -100000),
                list(c('missing -99', 'missing -77'), -99), list(c('sol se', 'missing -77'), -77),
                list('sol se\nOPTION missing -99', -99))
  for (x in forms) for (na in c(NA, NaN)) {
    rn <- prepare(with_na(c(2, 7), value = na), x[[1]])
    y <- dat$y1
    y[c(2, 7)] <- x[[2]]
    expect_equal(columns(rn), by_hand(y), info = toString(x[[1]]))
    expect_identical(rn$na_code, x[[2]])
  }
})

test_that("the files are those of the same data with the code written by hand (#339)", {
  d <- with_na(2)
  d$y1[1:4] <- c(100000, NA, 1/3, 1e-5)
  same_as_by_hand <- function(code) {
    h <- d
    h$y1[2] <- as.numeric(code)
    rn <- prepare(d, paste('missing', code))
    expect_identical(result_of(rn)[1:4], result_of(prepare(h, paste('missing', code)))[1:4], info = code)
    expect_identical(as.list(rn)$na_code, as.numeric(code))
  }
  for (code in c('-99', '-100000', '100000', '2147483647', '-2147483647')) same_as_by_hand(code)
  ## numbers have a decimal point there, whatever the user's options
  old <- options(OutDec = ',')
  on.exit(options(old))
  same_as_by_hand('-99')
})

test_that("a trait whose class refuses plain numbers is read as its numbers (#339)", {
  ## as the class 'units' does
  registerS3method('Ops', 'no_plain_339', function(e1, e2) {
    if (!inherits(e1, 'no_plain_339') || !inherits(e2, 'no_plain_339')) stop('both operands must have the class')
    NextMethod()
  })
  for (rows in list(integer(0), c(2, 7))) for (o in list(NULL, 'missing -99')) {
    d <- with_na(rows, rows[-1L])
    x <- d
    class(x$y1) <- class(x$y2) <- 'no_plain_339'
    expect_error(x$y1 == 0, 'both operands')
    for (traits in list('y1', c('y1', 'y2')))
      expect_identical(result_of(prepare(x, o, traits)), result_of(prepare(d, o, traits)),
                       info = toString(c(rows, o, traits)))
  }
})

test_that("with several traits only the traits with NA get the code (#339)", {
  rn <- prepare(with_na(c(2, 7), c(7, 8)), 'missing -99', c('y1', 'y2'))
  y <- dat[c('y1', 'y2')]
  y$y1[c(2, 7)] <- -99
  y$y2[c(7, 8)] <- -99
  expect_equal(columns(rn), by_hand(y))
  ## beside responses that hold the code already
  d <- with_na(c(2, 7), 8)
  d$y1[4] <- -99
  expect_equal(which(columns(prepare(d, 'missing -99', c('y1', 'y2'))) == -99, arr.ind = TRUE),
               rbind(c(2, 1), c(4, 1), c(7, 1), c(8, 2)), check.attributes = FALSE)
})

test_that("without the option, or with code 0, the files are those of data with 0 (#339)", {
  text <- function(rn) lapply(c('data_from_r.txt', 'renumf90.par', 'renf90.par', 'renf90.dat'),
                              function(f) readLines(file.path(rn$dir, f)))
  ## with a tab it is not the option for the programs
  for (o in list(NULL, 'missing 0', 'missing', 'missing\t-99', 'missing_h2 G_2_2_1_1/R_1_1')) {
    rn <- prepare(with_na(c(2, 7), 7:8), o, c('y1', 'y2'))
    expect_identical(text(rn), text(prepare(with_na(c(2, 7), 7:8, value = 0), o, c('y1', 'y2'))))
    expect_identical(rn$na_code, 0)
  }
  ## no NA, no code of a NA, whatever the option
  expect_null(prepare(dat, 'missing -99')$na_code)
  expect_null(prepare(with_na(2, value = 0))$na_code)
})

test_that("RENUMF90 finds the NA when it removes the records without a trait (#339)", {
  for (o in list(NULL, 'missing -99')) {
    rn <- prepare(with_na(c(2, 7), 7:8), c(o, 'remove_all_missing'), c('y1', 'y2'))
    expect_equal(columns(rn)[, 4], 1:7, info = toString(o))                    # animals by order: 7 has gone
    expect_equal(columns(rn)[7, 1], dat$y1[8], info = toString(o))
    expect_identical(rn$na_code, if (is.null(o)) 0 else -99)                   # of the animals 2 and 8
    rn <- prepare(with_na(c(2, 7)), c(o, 'remove_all_missing'))
    expect_equal(columns(rn)[, 1], dat$y1[-c(2, 7)], info = toString(o))
    expect_null(rn$na_code)
  }
})

test_that("a code that cannot be read stops the call when there are NA (#339)", {
  expect_match(outcome(prepare(with_na(2), 'missing 2*5')), "code of the option 'missing' cannot be read")
  expect_equal(columns(prepare(dat, 'missing 2*5')), by_hand(dat$y1))
})

fits_of <- function(rn, ...) list(
  function() remlf90_from_renum(rn, ...), function() gibbsf90_from_renum(rn, n_samples = 10L, ...),
  function() validate_prediction(rn, 1L, ...))

test_that("the option given only to the fit does not make the NA observations (#339)", {
  rn <- prepare(with_na(c(2, 7)))
  for (fit in fits_of(rn, progsf90.options = 'missing -99'))
    expect_match(outcome(fit()), 'would make them observations')
  ## no stop where the fit is right: the same code; the first option counts; no NA; the
  ## records with NA removed by RENUMF90, or by breedR as they have NA in an effect
  right <- list(list(rn, 'missing 0'), list(prepare(with_na(2), 'missing -99'), 'missing 0'),
                list(prepare(with_na(2, value = 0)), 'missing -99'),
                list(prepare(with_na(2), 'remove_all_missing'), 'missing -99'))
  d <- with_na(2)
  d$site[2] <- NA
  d$y1[4] <- 0
  expect_warning(dropped <- prepare(d), '1 rows have NA in effect columns')
  right <- c(right, list(list(dropped, 'missing -99')))
  ## the 0 of animal 4 is no NA: that of animal 7 has gone with its record
  d <- with_na(7, 7)
  d$y1[4] <- 0
  right <- c(right, list(list(prepare(d, 'remove_all_missing', c('y1', 'y2')), 'missing -99')))
  for (x in right) for (fit in fits_of(x[[1]], progsf90.options = x[[2]]))
    expect_identical(outcome(fit()), 'no error')
})

## The default starting variances, or those given in ...
start_from <- function(d, options = NULL, traits = 'y1', ...)
  with_stand_ins(renumf90_from_data(d, traits = traits, fixed = 'site', options = options,
                                    pedigree = data.frame(id = 1:8, sire = 0, dam = 0), ...))
with_zeros <- function(...) with_na(..., value = 0)

test_that("the result says which traits have zeros that their default starting variance leaves out (#349)", {
  both <- c('y1', 'y2')
  left_out <- function(...) start_from(...)$zeros_left_out
  expect_identical(left_out(with_zeros(c(2, 7))), 'y1')
  expect_identical(left_out(with_zeros(2, 7), traits = both), both)
  expect_identical(left_out(with_zeros(integer(0), 7), traits = both), 'y2')
  ## some of the starting variances given
  d <- cbind(with_zeros(2), block = rep(1:4, 2))
  expect_identical(left_out(d, genetic_variance = 5), 'y1')
  expect_identical(left_out(d, residual_variance = 10), 'y1')
  expect_identical(left_out(d, genetic_variance = 5, residual_variance = 10, random = 'block'), 'y1')
  expect_identical(left_out(d, genetic_variance = 5, residual_variance = 10, random = 'block',
                            random_variance = list(block = NULL)), 'y1')
  ## all of them
  expect_null(left_out(d, genetic_variance = 5, residual_variance = 10))
  expect_null(left_out(d, genetic_variance = 5, residual_variance = 10, random = 'block', random_variance = list(block = 1)))
  ## no zero, or an option given here
  expect_null(left_out(dat))
  expect_null(left_out(with_na(2)))
  for (o in c('missing -99', 'missing 0', 'missing', 'missing 2*5')) expect_null(left_out(with_zeros(2), o), info = o)
  ## a trait whose other values do not vary counts its zeros
  d <- with_zeros(integer(0), 7)
  d$y1 <- rep(0:1, 4)
  expect_null(left_out(d))
  expect_identical(left_out(d, traits = both), 'y2')
  ## zeros beside NA
  d <- with_na(2)
  d$y1[4] <- 0
  rn <- start_from(d)
  expect_identical(rn$zeros_left_out, 'y1')
  expect_identical(rn$na_code, 0)
})

test_that("zeros in records that are not fitted are not in the result (#349)", {
  d <- with_zeros(2)
  d$site[2] <- NA
  expect_warning(rn <- start_from(d), '1 rows have NA in effect columns')
  expect_null(rn$zeros_left_out)
  ## removed by RENUMF90, unless another trait keeps the record
  expect_null(start_from(with_zeros(2), 'remove_all_missing')$zeros_left_out)
  rn <- start_from(with_zeros(c(2, 7), 7), 'remove_all_missing', c('y1', 'y2'))
  expect_identical(rn$zeros_left_out, 'y1')
  expect_null(rn$na_code)
})

test_that("an option given only to the fit warns if it makes observations of zeros left out of the start (#349)", {
  ## what became of the fit, and its warnings
  run <- function(fit) {
    w <- character()
    out <- withCallingHandlers(outcome(fit()), warning = function(c) {
      w <<- c(w, conditionMessage(c))
      expect_null(conditionCall(c))
      invokeRestart('muffleWarning')
    })
    list(out, w)
  }
  rn <- start_from(with_zeros(2, 7), traits = c('y1', 'y2'))
  for (fit in fits_of(rn, progsf90.options = 'missing -99')) {
    x <- run(fit)
    expect_identical(x[[1]], 'no error')
    expect_length(x[[2]], 1L)
    expect_match(x[[2]], "leave out the zeros of y1, y2, .*observations.*wrong variances.*renumf90_from_data\\(\\)")
  }
  ## a code that cannot be read, as for the NA
  expect_length(run(fits_of(rn, progsf90.options = 'missing 2*5')[[1]])[[2]], 1L)
  saved <- rn
  saved$zeros_left_out <- NULL                     # by an earlier version, whose start counts the zeros
  given <- start_from(with_zeros(2), genetic_variance = 5, residual_variance = 10)
  for (x in list(list(rn, NULL), list(rn, 'missing 0'), list(rn, 'missing'), list(rn, 'sol se'), list(rn, 'missing\t-99'),
                 list(saved, 'missing -99'), list(given, 'missing -99'), list(start_from(dat), 'missing -99'),
                 list(start_from(with_zeros(2), 'missing -99'), 'missing -77'),
                 list(start_from(with_zeros(2), 'missing 0'), 'missing -99')))
    for (fit in fits_of(x[[1]], progsf90.options = x[[2]]))
      expect_identical(run(fit), list('no error', character()), info = toString(x[[2]]))
  ## with NA too the call stops, as before
  d <- with_na(2)
  d$y1[4] <- 0
  for (fit in fits_of(start_from(d), progsf90.options = 'missing -99')) {
    x <- run(fit)
    expect_match(x[[1]], 'would make them observations')
    expect_length(x[[2]], 0L)
  }
})

test_that("validate_prediction() masks with the code that its fit takes for missing (#339)", {
  masked <- function(rn, ...) {
    expect_identical(outcome(validate_prediction(rn, c(3L, 5L), ...)), 'no error')
    ## the whole fit has the data as they are
    expect_identical(columns(rn, 'validation_whole'), columns(rn))
    columns(rn, 'validation_partial')
  }
  y <- function(code) { y <- dat$y1; y[c(3, 5)] <- code; y }
  expect_equal(masked(prepare(dat)), by_hand(y(0)))
  expect_equal(masked(prepare(dat, 'missing 0')), by_hand(y(0)))
  expect_equal(masked(prepare(dat, 'missing -99')), by_hand(y(-99)))
  expect_equal(masked(prepare(dat, 'missing -100000')), by_hand(y(-100000)))
  for (o in list('missing -99', 'missing -99.7', c('missing -99', 'missing 0'), 'sol se\nOPTION missing -99'))
    expect_equal(masked(prepare(dat), progsf90.options = o), by_hand(y(-99)), info = toString(o))
  ## the option of the parameter file comes first
  expect_equal(masked(prepare(dat, 'missing -99'), progsf90.options = 'missing -77'), by_hand(y(-99)))
  ## one trait, or all
  two <- function(...) masked(prepare(with_na(2, 3), 'missing -99', c('y1', 'y2')), ...)
  traits <- c('y1', 'y2')
  expect_equal(two(trait = 2L), by_hand(with_na(2, c(3, 5), value = -99)[traits]))
  expect_equal(two(trait = NULL), by_hand(with_na(c(2, 3, 5), c(3, 5), value = -99)[traits]))
})

test_that("validate_prediction() stops before any fit at a code it cannot read (#339)", {
  rn <- prepare(dat)
  expect_match(outcome(validate_prediction(rn, 3L, progsf90.options = 'missing 2*5')),
               "code of the option 'missing' cannot be read")
  expect_false(file.exists(file.path(rn$dir, 'validation_whole')))
  ## nothing is masked in a file of the user
  f <- file.path(rn$dir, 'mine.txt')
  writeLines(sub('^13.5', '10', readLines(rn$data_file)), f)
  expect_identical(outcome(validate_prediction(rn, 3L, progsf90.options = 'missing 2*5', partial_data_file = f)), 'no error')
  expect_identical(readLines(file.path(rn$dir, 'validation_partial', 'renf90.dat')), readLines(f))
})
