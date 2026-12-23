### Values that are no number in the data given to renumf90() (#334) ###
context("renumf90() and values that are no number (#334)")

## No program is run: base::system2() is mocked. The stand-in for RENUMF90 does
## what RENUMF90 1.169 does with these columns: it copies a trait, a weight and a
## covariate as they are written and numbers the animals. The stand-in for BLUPF90+
## does what 2.73 does: it ends its reading, with no error, at the first record with
## text in a column it uses, skips blank lines, and prints how many records it read
## (gibbsf90+ writes 'read').
## `eol` is the line end of renf90.dat, of which 'as_written' is left as a copy.
fake_renumf90 <- function(par, eol) {
  after <- function(key) par[which(par == key) + 1L]
  int <- function(key) as.integer(strsplit(trimws(after(key)), ' +')[[1]])
  skip <- if ('SKIP_HEADER' %in% par) as.integer(after('SKIP_HEADER')) else 0L
  d <- strsplit(utils::tail(readLines(after('DATAFILE')), if (skip) -skip else Inf), ' +', useBytes = TRUE)
  col <- function(j) vapply(d, `[`, '', j)
  tr <- int('TRAITS'); w <- int('WEIGHT(S)'); passed <- int('FIELDS_PASSED TO OUTPUT')
  eff <- strsplit(par[which(par == 'EFFECT') + 1L], ' +')
  covs <- vapply(eff, function(e) if (e[length(tr) + 1L] == 'cov') as.integer(e[1L]) else 0L, 1L)
  covs <- covs[covs > 0]
  out <- c(lapply(tr, col), lapply(w, col), list(seq_along(d)), lapply(covs, col), lapply(passed, col))
  animal <- length(tr) + length(w) + 1L
  at <- function(j) paste(rep(j, length(tr)), collapse = ' ')
  file.copy(after('FILE'), 'renadd01.ped', overwrite = TRUE)
  writeLines(c(
    'DATAFILE', ' renf90.dat', 'NUMBER_OF_TRAITS', paste('          ', length(tr)),
    'NUMBER_OF_EFFECTS', paste('          ', 1L + length(covs)),
    'OBSERVATION(S)', paste('   ', paste(seq_along(tr), collapse = '    ')),
    'WEIGHT(S)', if (length(w)) paste('   ', length(tr) + 1L) else ' ',
    'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]',
    paste0(' ', at(animal), '         6 cross '),
    if (length(covs)) paste0(' ', vapply(animal + seq_along(covs), at, ''), '         1 cov'),
    'RANDOM_RESIDUAL VALUES', '   10.000    ', ' RANDOM_GROUP', '     1',
    ' RANDOM_TYPE', ' add_an_upginb', ' FILE', 'renadd01.ped      ', '(CO)VARIANCES',
    '   5.0000    ', grep('^OPTION', par, value = TRUE)), 'renf90.par')
  con <- file('renf90.dat', 'wb')
  writeLines(paste0(' ', do.call(paste, out)), con, sep = eol, useBytes = TRUE)
  close(con)
  file.copy('renf90.dat', 'as_written', overwrite = TRUE)
  c(' Wrote renumbered data "renf90.dat" 6 records', '* END  job     Wall time: 12-22-2026')
}
fake_reader <- function(used, word) {
  d <- strsplit(sub('^ +', '', readLines('renf90.dat'), useBytes = TRUE), ' +', useBytes = TRUE)
  d <- d[lengths(d) > 0]
  text <- vapply(d, function(x) anyNA(suppressWarnings(as.numeric(x[used]))), TRUE)
  n <- if (any(text)) which(text)[1L] - 1L else length(d)
  writeLines(c('trait/effect level  solution          s.e.', '   1   1         1          1.5   0.5'), 'solutions')
  c(sprintf('%s %d records in .28 s,  %d nonzeroes', word, n, 2L * n), ' *** End program ***')
}
## Evaluate `call` with the stand-ins; the fitting programs use columns `used`
with_stand_ins <- function(call, used = 1:2, eol = '\n') {
  bin <- breedR_workdir('bin_334_')
  renum <- renumf90_file(breedR.os.type())
  gibbs <- if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'
  reml <- progsf90_files(breedR.os.type())
  validation <- if (breedR.os.type() == 'windows') 'validationf90.exe' else 'validationf90'
  file.create(file.path(bin, c(renum, gibbs, reml, validation)))
  old <- breedR.getOption('breedR.bin')
  breedR.setOption('breedR.bin', bin)
  on.exit({
    breedR.setOption('breedR.bin', old)
    unlink(bin, recursive = TRUE)
  })
  real_system2 <- base::system2
  local_mocked_bindings(
    system2 = function(command, args = character(), ..., input = NULL) {
      if (basename(command) == renum) return(fake_renumf90(readLines(input), eol))
      if (basename(command) == gibbs) return(fake_reader(used, 'read'))
      if (basename(command) %in% reml) return(fake_reader(used, 'Read'))
      if (basename(command) == validation) return('accuracy 0.5')
      real_system2(command, args, ..., input = input)
    }, .package = 'base')
  tryCatch(call, error = conditionMessage)
}
stop_of <- function(...) if (is.character(x <- with_stand_ins(...))) x else 'no error'

## Columns: animal, trait 1, trait 2, weight, covariate, text
records <- c('a 11.5 21.5 1.5 3.5 t', 'b 12.5 22.5 1.5 3.5 t', 'c 13.5 23.5 1.5 3.5 t',
             'd 14.5 24.5 1.5 3.5 t', 'e 15.5 25.5 1.5 3.5 t', 'f 16.5 26.5 1.5 3.5 t')
with_value <- function(value, column, record = 4L) {
  x <- strsplit(records, ' ')
  for (r in record) x[[r]][column] <- value
  vapply(x, paste, '', collapse = ' ')
}
renum_of <- function(lines, traits = 2L, covariate = NULL, ...) {
  d <- breedR_workdir('in_334_')
  writeLines(lines, file.path(d, 'd.txt'))
  writeLines(paste(letters[1:6], 0, 0), file.path(d, 'p.txt'))
  k <- length(traits)
  renumf90(datafile = 'd.txt', traits = traits, residual_variance = diag(10, k), dir = d,
           effects = c(list(list(pos = rep(1L, k), type = 'cross', form = 'alpha', random = 'animal',
                                 file = 'p.txt', covariances = diag(5, k))),
                       if (!is.null(covariate)) list(list(pos = rep(covariate, k), type = 'cov'))), ...)
}
dat_of <- function(rn) if (is.character(rn)) rn else trimws(readLines(rn$data_file))

test_that("a trait value that is no number stops the call and names the record (#334)", {
  for (v in c('abc', '1.2.3', '12,5', '12,1', '5/3', '2*5', '.', '-', "'5'", '1+2', 'Inf', '-Inf', '1e39', '1d400')) {
    msg <- stop_of(renum_of(with_value(v, 2L)))
    expect_true(any(grepl(paste0("record 4: '", v, "' (trait 1)"), msg, fixed = TRUE)), info = v)
  }
})

test_that("the forms of a number that the programs read are left alone (#334)", {
  for (v in c('5', '-5', '+3', '1.', '.5', '1e5', '1d5', '1D-5', '1.5E+02', '5,', '0',
              '18.8960000000000000000001')) {
    rn <- with_stand_ins(renum_of(with_value(v, 2L)))
    expect_identical(dat_of(rn), c('11.5 1', '12.5 2', '13.5 3', paste(v, 4), '15.5 5', '16.5 6'), info = v)
  }
})

test_that("each trait, the weight and a covariate are checked, other columns are not (#334)", {
  call <- function(value, column, get = stop_of) get(
    renum_of(with_value(value, column), traits = 2:3, weights = 4L, covariate = 5L, fields_passed = 6L))
  expect_match(call('abc', 3L), "record 4: 'abc' (trait 2)", fixed = TRUE, all = FALSE)
  expect_match(call('NA', 4L), "record 4: 'NA' (weight)", fixed = TRUE, all = FALSE)
  expect_match(call('NA', 5L), "record 4: 'NA' (covariate, effect 2)", fixed = TRUE, all = FALSE)
  rn <- call('NA', 6L, with_stand_ins)
  expect_identical(dat_of(rn)[4], '14.5 24.5 1.5 4 3.5 NA')
  ## the name of an animal is text
  expect_identical(dat_of(call('NA', 1L, with_stand_ins))[4], '14.5 24.5 1.5 4 3.5 t')
})

test_that("ten values are named, and the number of the others (#334)", {
  many <- rep(with_value('abc', 2L), 2L)
  many[1:12] <- with_value('abc', 2L, 1:6)
  msg <- stop_of(renum_of(many))
  expect_match(msg, "record 10: 'abc' (trait 1)\n  ... and 2 more", fixed = TRUE)
  expect_false(grepl('record 11', msg, fixed = TRUE))
})

test_that("a latin1 byte in the data gives no warning and no other error (#334)", {
  latin1 <- paste0('s', rawToChar(as.raw(0xe9)))
  ## in a passed column the call goes on, also when a NA is written with the code
  expect_silent(rn <- with_stand_ins(renum_of(with_value(latin1, 6L), fields_passed = 6L)))
  expect_length(readLines(rn$data_file), 6L)
  x <- with_value(latin1, 6L)
  x[4] <- sub('14.5', 'NA', x[4], fixed = TRUE, useBytes = TRUE)
  expect_silent(rn <- with_stand_ins(renum_of(x, fields_passed = 6L)))
  expect_identical(readBin(rn$data_file, 'raw', 1000L),
                   charToRaw(paste0(' 11.5 1 t\n 12.5 2 t\n 13.5 3 t\n 0 4 ', latin1,
                                    '\n 15.5 5 t\n 16.5 6 t\n')))
  expect_silent(msg <- stop_of(renum_of(with_value(latin1, 2L))))
  expect_match(msg, "record 4: 's<e9>' (trait 1)", fixed = TRUE)
})

test_that("records are counted without the header, and a parameter file is checked too (#334)", {
  expect_match(stop_of(renum_of(c('id y1 y2 w x t', with_value('abc', 2L)), skip_header = 1L)),
               "record 4: 'abc' (trait 1)", fixed = TRUE, all = FALSE)
  d <- breedR_workdir('in_334_')
  writeLines(with_value('abc', 2L), file.path(d, 'd.txt'))
  writeLines(paste(letters[1:6], 0, 0), file.path(d, 'p.txt'))
  par <- file.path(breedR_workdir('par_334_'), 'my.par')
  writeLines(c('DATAFILE', 'd.txt', 'TRAITS', '2', 'FIELDS_PASSED TO OUTPUT', '', 'WEIGHT(S)', '',
               'RESIDUAL_VARIANCE', '10', 'EFFECT', '1 cross alpha', 'RANDOM', 'animal', 'FILE',
               'p.txt', '(CO)VARIANCES', '5'), par)
  expect_match(stop_of(renumf90(parfile = par, dir = d)), "record 4: 'abc' (trait 1)",
               fixed = TRUE, all = FALSE)
})

fits_of <- function(rn, ...) list(
  function() remlf90_from_renum(rn, ...), function() gibbsf90_from_renum(rn, n_samples = 10L, ...),
  function() suppressMessages(validate_prediction(rn, 1L, effect = 1L, ...)))

test_that("a fit that read fewer records than the data has is not returned (#334)", {
  ## a passed column, that an option of the fit can use, is not checked by renumf90()
  lines <- sub('t$', '1', records)
  lines[4] <- sub('1$', 'NA', lines[4])
  rn <- with_stand_ins(renum_of(lines, fields_passed = 6L))
  for (fit in fits_of(rn)) {
    expect_match(stop_of(fit(), used = 1:3), 'read 3 of the 6 records', all = FALSE)
    ## all are read when no option uses the column
    expect_identical(stop_of(fit()), 'no error')
  }
  ## the partial data of validate_prediction() are counted on their own
  partial <- function(x) {
    f <- file.path(rn$dir, 'partial.txt')
    writeLines(x, f)
    stop_of(suppressMessages(validate_prediction(rn, 1L, effect = 1L, partial_data_file = f)))
  }
  expect_match(partial(c('1 1 1', 'NA 2 1')), 'read 1 of the 2 records', all = FALSE)
  expect_identical(partial(c('1 1 1', '', '2 2 1')), 'no error')
})

test_that("the count of records is read as the programs print it (#334)", {
  n <- function(line) tryCatch({
    check_records_read(line, 116, 'dir')
    'accepted'
  }, error = conditionMessage)
  ## BLUPF90+ 2.73 and GIBBSF90+ 3.24 on Windows, 2.76 and 3.29 on Linux
  lines <- c('Read 116 records in .28 s,  234 nonzeroes',
             ' read          116  records in   0.2500000      s,          232  nonzeroes',
             'Read 116 records in 1.66 s,  353 nonzeroes',
             ' read          116  records in   0.1670790      s,                   353')
  for (l in lines) {
    expect_identical(n(c(l, 'Read 124 additive pedigrees')), 'accepted', info = l)
    expect_match(n(sub('116', ' 59', l)), 'read 59 of the 116 records', info = l)
  }
  expect_match(n('Read 0 records in .34 s,  0 nonzeroes'), 'read 0 of the 116 records')
  expect_match(n(c(' # (co)variance matrices=           1',
                   '           5 > # levels : effect=           1   trait=           1')), 'did not print how many')
  ## a latin1 byte in the output, as of the name of a file
  latin1 <- paste0(' data file: s', rawToChar(as.raw(0xe9)), '.dat')
  expect_silent(msg <- n(c(latin1, lines[1])))
  expect_identical(msg, 'accepted')
})

test_that("NA in a trait is written as the missing code of the parameter file (#334)", {
  for (v in c('NA', 'NaN')) {
    rn <- with_stand_ins(renum_of(with_value(v, 2L, c(1L, 4L))))
    expect_identical(dat_of(rn), c('0 1', '12.5 2', '13.5 3', '0 4', '15.5 5', '16.5 6'))
    expect_identical(stop_of(remlf90_from_renum(rn)), 'no error')
  }
  rn <- with_stand_ins(renum_of(with_value('NA', 3L), traits = 2:3, options = 'missing -99'))
  expect_identical(dat_of(rn)[3:5], c('13.5 23.5 3', '14.5 -99 4', '15.5 25.5 5'))
  expect_match(stop_of(renum_of(with_value('NA', 2L), options = 'missing abc')),
               "code of the option 'missing' cannot be read", all = FALSE)
})

test_that("only the trait fields with NA change in the file that RENUMF90 wrote (#334)", {
  x <- records
  x[2] <- 'b NA 22.5 1.5 3.5 NA'
  x[3] <- 'c 13.5 NaN 1.5 3.5 NaN'
  x[5] <- 'e NA NA 1.5 3.5 t'
  for (eol in c('\n', '\r\n')) {
    rn <- with_stand_ins(renum_of(x, traits = 2:3, weights = 4L, covariate = 5L, fields_passed = 6L,
                                  options = 'missing -99'), eol = eol)
    text <- function(f) {
      f <- file.path(rn$dir, f)
      rawToChar(readBin(f, 'raw', file.size(f)))
    }
    was <- text('as_written')
    now <- text('renf90.dat')
    ## fields, one after another: record, then column of 6 (two traits, weight, animal, covariate, text)
    fields <- function(x) matrix(scan(text = x, what = '', quiet = TRUE, na.strings = character(0)), ncol = 6, byrow = TRUE)
    changed <- which(fields(was) != fields(now), arr.ind = TRUE)
    changed <- changed[order(changed[, 1], changed[, 2]), ]
    expect_equal(unname(changed), rbind(c(2, 1), c(3, 2), c(5, 1), c(5, 2)))
    expect_identical(fields(now)[changed], rep('-99', 4))
    ## blanks and line ends
    expect_identical(gsub('[^ \r\n]+', 'x', now), gsub('[^ \r\n]+', 'x', was))
    expect_identical(now, paste0(c(
      ' 11.5 21.5 1.5 1 3.5 t', ' -99 22.5 1.5 2 3.5 NA', ' 13.5 -99 1.5 3 3.5 NaN',
      ' 14.5 24.5 1.5 4 3.5 t', ' -99 -99 1.5 5 3.5 t', ' 16.5 26.5 1.5 6 3.5 t'), eol, collapse = ''))
  }
  ## without NA the file is not written at all
  rn <- with_stand_ins(renum_of(records), eol = '\r\n')
  expect_identical(unname(tools::md5sum(rn$data_file)),
                   unname(tools::md5sum(file.path(rn$dir, 'as_written'))))
})

test_that("a missing option given only to the fit does not make the NA observations (#334)", {
  rn <- with_stand_ins(renum_of(with_value('NA', 2L)))
  for (fit in fits_of(rn, progsf90.options = 'missing -99'))
    expect_match(stop_of(fit()), 'would make them observations', all = FALSE)
  for (fit in fits_of(rn, progsf90.options = 'missing 0'))
    expect_identical(stop_of(fit()), 'no error')
  ## the parameter file has a code: the programs follow that one, not the later
  own <- with_stand_ins(renum_of(with_value('NA', 2L), options = 'missing -99'))
  expect_identical(stop_of(remlf90_from_renum(own, progsf90.options = 'missing 0')), 'no error')
  ## the file has no NA: the user's own code is the user's
  none <- with_stand_ins(renum_of(with_value('-99', 2L)))
  expect_identical(stop_of(remlf90_from_renum(none, progsf90.options = 'missing -99')), 'no error')
})

test_that("a result of an earlier version, without the code, is still fitted (#334)", {
  earlier <- function(lines) {
    rn <- with_stand_ins(renum_of(records))
    writeLines(lines, rn$data_file)
    c(parse_renumf90(rn$dir), list(dir = rn$dir))
  }
  rn <- earlier(c('0 1', '12.5 2'))
  for (fit in c(fits_of(rn), fits_of(rn, progsf90.options = 'missing -99')))
    expect_identical(stop_of(fit()), 'no error')
  ## but not when its data file has the text NA
  for (fit in fits_of(earlier(c('11.5 1', 'NA 2'))))
    expect_match(stop_of(fit()), 'read 1 of the 2 records', all = FALSE)
})
