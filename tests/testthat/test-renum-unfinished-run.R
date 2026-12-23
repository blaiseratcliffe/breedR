### renumf90() when RENUMF90 stops before the end of its run (#329) ###
context("renumf90() and runs that RENUMF90 does not finish (#329)")

## No program is run: base::system2() is mocked. The stand-in does with the data
## file what RENUMF90 1.169 does: it writes renf90.par, the pedigree and the
## _XrefID file, then a line for each record, and stops at the first one that
## lacks a column asked for, with what it has of that record already written. It
## exits 0 in both cases, and does not touch an earlier renf90.dat when it stops
## before the first value. The lines it prints are copied from real runs
## (globulus, 116 records), but for the numbers and fields of the record.
data_line <- ' Wrote renumbered data "renf90.dat" 116 records'
end_line <- '* END  job     Wall time: 12-22-2026  20h 30m 55s 514'
finished <- c(' Wrote parameter file "renf90.par"',
              ' write renf90.par done in   0.0000000E+00  seconds', ' writing renf90.dat',
              data_line, ' write renf90.dat done in   0.0000000E+00  seconds',
              ' Wrote field information "renf90.fields" for 3 fields in data',
              ' save_renum_table done in   0.0000000E+00  seconds', end_line)
stopped <- function(column, fields, record)
  c(finished[1:3],
    paste(' Error. Colunm to output > number of fields of input file', column, length(fields)),
    rbind(formatC(paste0(' ', fields), width = -80), '  '),
    sprintf(' * at%12d -th record', record))
fake_renumf90 <- function(par, printed) {
  force(par)                    # it may be read from the renf90.par written below
  after <- function(key) par[which(par == key) + 1L]
  column <- function(key) suppressWarnings(as.integer(after(key)))
  writeLines(c('DATAFILE', ' renf90.dat', 'NUMBER_OF_TRAITS', '           1',
               'RANDOM_GROUP', '     1', ' FILE', 'renadd01.ped      '), 'renf90.par')
  file.copy(after('FILE'), 'renadd01.ped', overwrite = TRUE)
  for (snp in after('SNP_FILE')) writeLines('1 1', paste0(snp, '_XrefID'))
  ## the trait, the weight, the animal and the passed column, in this order
  columns <- c(column('TRAITS'), column('WEIGHT(S)'), 1L, column('FIELDS_PASSED TO OUTPUT'))
  columns <- columns[!is.na(columns)]
  records <- strsplit(readLines(after('DATAFILE')), ' +')
  out <- character(0)
  stop_lines <- NULL
  for (i in seq_along(records)) {
    lacks <- which(columns > length(records[[i]]))[1]
    values <- records[[i]][if (is.na(lacks)) columns else columns[seq_len(lacks - 1L)]]
    if (length(values)) out <- c(out, paste('', paste(values, collapse = ' ')))
    if (is.na(lacks)) next
    stop_lines <- stopped(columns[lacks], records[[i]], i)
    break
  }
  if (length(out)) writeLines(out, 'renf90.dat')
  else if (!file.exists('renf90.dat')) file.create('renf90.dat')
  if (is.null(stop_lines)) printed else stop_lines
}

## Evaluate `calls` with the stand-ins; the data that each fit would read.
## `printed` is what RENUMF90 prints when it gets to the last record.
fits_of <- function(calls, printed = finished) {
  bin <- breedR_workdir('bin_329_')
  renum <- renumf90_file(breedR.os.type())
  reml <- progsf90_files(breedR.os.type())
  file.create(file.path(bin, c(renum, reml)))
  old <- breedR.getOption('breedR.bin')
  breedR.setOption('breedR.bin', bin)
  on.exit({
    breedR.setOption('breedR.bin', old)
    unlink(bin, recursive = TRUE)
  })
  real_system2 <- base::system2
  seen <- list()
  local_mocked_bindings(
    system2 = function(command, args = character(), ..., input = NULL) {
      if (basename(command) == renum) return(fake_renumf90(readLines(input), printed))
      if (!basename(command) %in% reml)
        return(real_system2(command, args, ..., input = input))
      seen[[length(seen) + 1L]] <<- readLines('renf90.dat')
      sprintf('Read %d records in .28 s,  9 nonzeroes', length(readLines('renf90.dat')))
    }, .package = 'base')
  force(calls)
  seen
}
outcome <- function(expr) tryCatch({
  expr
  'no error'
}, error = conditionMessage)
no_end <- 'RENUMF90 stopped before the end of its run'

## Five records of animal, y1 and y2, whole or with one that lacks y2
new_dir <- function() breedR_workdir('renum_329_')
whole <- c('1 1.5 9.5', '2 2.5 8.5', '3 3.5 7.5', '4 4.5 6.5', '5 5.5 5.5')
short <- function(i) replace(whole, i, sub(' [^ ]+$', '', whole[i]))
inputs <- function() {
  src <- new_dir()
  put <- function(x, f) writeLines(x, file.path(src, f))
  put(whole, 'd.txt')
  for (i in c(1, 3, 5)) put(short(i), paste0('short', i, '.txt'))
  put(paste(1:5, 0, 0), 'p.txt')
  put(paste(1:5, 0, c(0, 0, 0, 0, 1)), 'q.txt')
  put(paste(1:5, '01210'), 'geno.txt')
  src
}
call_on <- function(src, datafile, trait, ped = 'p.txt', ...)
  renumf90(datafile = file.path(src, datafile), traits = trait, residual_variance = 10,
           effects = list(list(pos = 1, type = 'cross', form = 'alpha', random = 'animal',
                               file = file.path(src, ped), covariances = 5)), ...)
lines_in <- function(d) readLines(file.path(d, 'renf90.dat'))

test_that("renumf90() stops, with the program's message, when RENUMF90 stops at a record (#329)", {
  src <- inputs()
  on.exit(unlink(src, recursive = TRUE))
  snp <- file.path(src, 'geno.txt')
  ## data file, trait; the column that is missing, the record it stops at, the
  ## number of its fields, the lines in renf90.dat; further arguments
  cases <- list(
    list('d.txt', 99, 99, 1, 3, 0),
    list('d.txt', 3, 99, 1, 3, 1, weights = 99),
    list('d.txt', 3, 99, 1, 3, 1, fields_passed = 99),
    list('short1.txt', 3, 3, 1, 2, 0),
    list('short3.txt', 3, 3, 3, 2, 2),
    list('short5.txt', 3, 3, 5, 2, 4),
    list('short3.txt', 3, 3, 3, 2, 2, snp_file = snp))
  for (i in seq_along(cases)) {
    x <- cases[[i]]
    info <- paste('case', i)
    d <- new_dir()
    fits_of(msg <- outcome(do.call(call_on, c(list(src, x[[1]], x[[2]], dir = d), x[-(1:6)]))))
    expect_length(lines_in(d), x[[6]])                    # empty, or cut short
    expect_match(msg, no_end, fixed = TRUE, info = info)
    expect_match(msg, d, fixed = TRUE, info = info)
    expect_match(msg, paste0('number of fields of input file ', x[[3]], ' ', x[[5]], '\n'),
                 fixed = TRUE, info = info)
    expect_match(msg, paste0('\\* at +', x[[4]], ' -th record$'), info = info)
    unlink(d, recursive = TRUE)
  }
})

test_that("the message keeps the program's reason and the record as it printed them (#329)", {
  src <- inputs()
  on.exit(unlink(src, recursive = TRUE))
  shown <- function(extra) {
    writeLines(paste(whole, extra), file.path(src, 'more.txt'))
    fits_of(msg <- outcome(call_on(src, 'more.txt', 99)))
    trimws(strsplit(sub('.*\nOutput:\n', '', msg), '\n')[[1]])
  }
  ## 33 fields: the reason is 68 lines from the end, the first of 21 shown
  out <- shown(paste(rep(1, 30), collapse = ' '))
  expect_length(out, 21)
  expect_match(out[1], 'number of fields of input file 99 33', fixed = TRUE)
  ## 8 fields: the reason is one of the last 20 lines and is shown once; equal
  ## fields are all shown
  out <- shown('7 7 7 8 8')
  expect_length(grep('^Error', out), 1)
  expect_identical(out[grepl('^[0-9.]+$', out)], c('1', '1.5', '9.5', '7', '7', '7', '8', '8'))
})

## This says what renumf90() does with the output, not what the real program does:
## RENUMF90 1.169 on Windows exits with status 47 for a valid file of the name
## renf90.par, as it cannot write its own renf90.par over the file it reads.
test_that("a given parameter file is checked in the same way, whatever its name (#329)", {
  src <- inputs()
  on.exit(unlink(src, recursive = TRUE))
  for (name in c('my.par', 'renf90.par')) for (data in c('short3.txt', 'd.txt')) {
    par <- file.path(src, name)
    writeLines(c('DATAFILE', file.path(src, data), 'TRAITS', '3', 'FILE', file.path(src, 'p.txt')), par)
    d <- new_dir()
    fits_of(msg <- outcome(renumf90(parfile = par, dir = d)))
    expect_match(msg, if (data == 'd.txt') '^no error$' else no_end, info = paste(name, data))
    unlink(d, recursive = TRUE)
  }
})

test_that("renumf90_from_data() stops at a row whose empty string leaves a column out (#329)", {
  dat <- data.frame(id = 1:5, site = c('a', 'b', 'a', '', 'b'), y = c(1.5, 2.5, 3.5, 4.5, 5.5))
  ped <- data.frame(id = 1:5, sire = 0, dam = 0)
  from_data <- function(x) {
    d <- new_dir()
    on.exit(unlink(d, recursive = TRUE))
    outcome(renumf90_from_data(x, 'y', fixed = 'site', pedigree = ped, dir = d,
                               genetic_variance = 5, residual_variance = 10))
  }
  fits_of({
    msg <- from_data(dat)
    ok <- from_data(transform(dat, site = 'a'))
  })
  expect_match(msg, no_end, fixed = TRUE)
  expect_match(msg, '\\* at +4 -th record$')
  expect_identical(ok, 'no error')
})

test_that("a stopped call in a used 'dir' does not pass off the earlier data as its own (#329)", {
  src <- inputs()
  on.exit(unlink(src, recursive = TRUE))
  ## second call: data file, trait, pedigree; whether the earlier result keeps its files
  cases <- list(list('d.txt', 99, 'p.txt', TRUE), list('short1.txt', 3, 'p.txt', TRUE),
                list('short3.txt', 3, 'p.txt', FALSE), list('d.txt', 99, 'q.txt', FALSE))
  for (x in cases) {
    info <- paste(x[[1]], x[[2]], x[[3]])
    d <- new_dir()
    seen <- fits_of({
      r1 <- call_on(src, 'd.txt', 2, dir = d)
      ## a line of its own, to tell the first call's file from the second's
      cat('OPTION first_call\n', file = file.path(d, 'renf90.par'), append = TRUE)
      before <- readLines(file.path(d, 'renf90.par'))
      files <- list.files(d, all.files = TRUE)
      msg <- outcome(call_on(src, x[[1]], x[[2]], x[[3]], dir = d))
      after <- readLines(file.path(d, 'renf90.par'))
      left <- setdiff(list.files(d, all.files = TRUE), files)
      again <- outcome(remlf90_from_renum(r1))
    })
    expect_match(msg, no_end, fixed = TRUE, info = info)
    expect_identical(after, before, info = info)          # put back, as #326 decided
    expect_identical(left, character(0), info = info)     # nothing set aside is left
    if (x[[4]]) {
      expect_identical(again, 'no error', info = info)
      expect_identical(seen, list(c(' 1.5 1', ' 2.5 2', ' 3.5 3', ' 4.5 4', ' 5.5 5')), info = info)
    } else {
      expect_match(again, 'does not have its own files', fixed = TRUE, info = info)
      expect_identical(seen, list(), info = info)
    }
    unlink(d, recursive = TRUE)
  }
})

## What older versions print at the end of a run, from their documentation, in
## which no '* END  job' is seen; shortened to the first and the last lines.
wiki_1.93 <- c(                 # sample printout of the RENUMF90 page of the BLUPF90 wiki
  ' RENUMF90 version 1.93', ' name of parameter file? testpar1                                ',
  ' datafile:data.test                                         ',
  ' Total number of animals:           7', '',
  ' Wrote parameter file "renf90.par"', ' Wrote renumbered data "renf90.dat"')
manual_1.157 <- c(              # output log in the BLUPF90 manual
  'RENUMF90 version 1.157 with zlib', '   testpar1', '   datafile:data',
  'Wrote parameter file "renf90.par"', 'Wrote renumbered data "renf90.dat" 7 records',
  'Wrote field information "renf90.fields" for 4 fields in data')

test_that("a finished run is accepted by either of its two lines, without a warning (#329)", {
  src <- inputs()
  on.exit(unlink(src, recursive = TRUE))
  accepted <- list(
    finished, wiki_1.93, manual_1.157,
    ## the end line alone, however it is spaced and also when it is not the last
    setdiff(finished, data_line), '* END  job ', '* END job', '  *  END   job  Wall time: 1',
    c(end_line, 'a line of stderr'),
    ## the data line alone, spaced otherwise
    '  Wrote  renumbered   data "renf90.dat"')
  for (i in seq_along(accepted)) {
    d <- new_dir()
    expect_silent(fits_of(r <- call_on(src, 'd.txt', 3, dir = d), accepted[[i]]))
    expect_identical(r$output, accepted[[i]], info = paste(i))
    expect_length(lines_in(r$dir), length(whole))
    unlink(d, recursive = TRUE)
  }
})

test_that("a run that printed neither line has no result, whatever else it printed (#329)", {
  src <- inputs()
  on.exit(unlink(src, recursive = TRUE))
  for (printed in list(setdiff(finished, c(data_line, end_line)), character(0),
                       c(finished[1:3], ' END', ' Wrote renumbered pedigree "renadd01.ped"'))) {
    d <- new_dir()
    fits_of(msg <- outcome(call_on(src, 'd.txt', 3, dir = d)), printed)
    expect_match(msg, no_end, fixed = TRUE)
    unlink(d, recursive = TRUE)
  }
})

test_that("a latin1 byte in a record that RENUMF90 echoes gives no warning (#329)", {
  src <- inputs()
  on.exit(unlink(src, recursive = TRUE))
  latin1 <- paste0('    105 s', rawToChar(as.raw(0xe9)), '1 14.006 14.48')
  d <- new_dir()
  on.exit(unlink(d, recursive = TRUE), add = TRUE)
  for (lines in list(finished, wiki_1.93, end_line)) {
    expect_silent(fits_of(r <- call_on(src, 'd.txt', 3, dir = d), c(latin1, lines)))
    expect_length(lines_in(r$dir), length(whole))
  }
  ## nor does it hide the message of a run that stopped
  expect_silent(fits_of(msg <- outcome(call_on(src, 'd.txt', 3, dir = d)), c(latin1, finished[1:3])))
  expect_true(grepl(no_end, msg, fixed = TRUE, useBytes = TRUE))
})
