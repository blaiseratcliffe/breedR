### Reading gibbs_samples for any number of (co)variance components (#299) ###
context("gibbs_samples of any number of (co)variance components (#299)")

## gibbsf90+ (ver. 3.24) opens gibbs_samples with a line '-1 k 4', k being the
## number of (co)variance components it samples, and one mapping line
## 'position eff1 eff2 trt1 trt2' per component. Each stored round is then a
## line 'round k' and its k values, seven to a line, with an empty line after
## a line of seven that ends them: with 7 components a round is a round line,
## a line of seven values and an empty line; with 9, a line of seven and a
## line of two. The fixtures inst/testdata/issue299_k*.gibbs_samples are real
## output, cut to their first rounds (see index.json).
fixture <- function(k)
  readLines(file.path(testdata, paste0('issue299_', k, '.gibbs_samples')))

gibbs_dir <- function(lines, key) {
  dir <- file.path(tempdir(), paste0('issue299_', key))
  dir.create(dir, showWarnings = FALSE)
  writeLines(lines, file.path(dir, 'gibbs_samples'))
  dir
}

## The samples as the header lays them out, read without breedR: all the
## numbers in the file in order, less the header's 3 + 5k, in blocks of k + 2
## (the round, k, and the round's k values), whatever lines they are on
by_header <- function(lines) {
  x <- scan(text = lines, quiet = TRUE)
  k <- x[2]
  b <- matrix(x[-seq_len(3 + 5 * k)], nrow = k + 2)
  stopifnot(all(b[2, ] == k))
  m <- t(b[-(1:2), , drop = FALSE])
  dimnames(m) <- list(b[1, ], paste0('V', seq_len(k)))
  m
}

test_that("parse_gibbs_results() reads every round of a model with 6 to 21 components", {
  for (k in c('k06', 'k07', 'k09', 'k14', 'k16', 'k21')) {
    lines <- fixture(k)
    dir <- gibbs_dir(lines, k)
    expect_warning(s <- parse_gibbs_results(dir)$samples, NA)
    unlink(dir, recursive = TRUE)
    expect_identical(s, by_header(lines), label = k)
  }
})

test_that("each sampled value is in the column of its component", {
  s <- function(k) {
    dir <- gibbs_dir(fixture(k), k)
    on.exit(unlink(dir, recursive = TRUE))
    parse_gibbs_results(dir)$samples
  }

  ## Three sites as traits, block and residual (7 components): the block
  ## variances, then the residual (co)variances 11, 12, 22, 33
  s7 <- s('k07')
  expect_identical(dim(s7), c(3L, 7L))
  expect_identical(rownames(s7), c('1', '2', '3'))
  expect_equal(unname(s7['1', ]),
               c(78750, 93390, 49500, 16820, -1058, 9859, 16580))
  expect_equal(unname(s7[, 5]), c(-1058, -437, -618.2))

  ## 9 components, 200 rounds with a burn-in of 50 and every 7th stored:
  ## rows are named by round; the residual variances are on the second line
  s9 <- s('k09')
  expect_identical(rownames(s9), c('56', '63', '70'))
  expect_equal(unname(s9['63', ]),
               c(180200, -39770, -134700, 86200, -34690, 157800, 16010,
                 9011, 21620))

  ## 14 components: the second line of a round is columns 8 to 14
  s14 <- s('k14')
  expect_equal(unname(s14['2', 7:8]), c(1.212, 4.348))
  expect_equal(unname(s14['2', 14]), 34.74)

  ## Two traits with direct and competition genetic effects (effects 2 and
  ## 3, mapping lines 1 to 10), the pec (effect 18) and the residual:
  ## column 6 is mapping line 6, effects 2 and 3 of traits 2 and 1
  s16 <- s('k16')
  expect_equal(unname(s16['2', c(6, 11, 16)]), c(-1.214, 1265, 108))

  ## 21 components: three full lines and an empty one
  s21 <- s('k21')
  expect_equal(unname(s21['2', c(7, 8, 14, 15, 21)]),
               c(2.399, 7.12, 3.417, 2.279, 14.93))
})

test_that("a gibbs_samples that cannot be read gives NULL and a warning that says why", {
  k06 <- fixture('k06'); k07 <- fixture('k07'); k09 <- fixture('k09')
  unreadable <- list(
    ## real: rounds 7 and 8 of a diverging chain declare 12 and 10 of the
    ## 16 components, without saying which
    dropped = fixture('k16_dropped'),
    ## a value missing from round 63
    short = sub('^(   9011\\.).*$', '\\1', k09),
    ## the values of round 1 missing
    no_values = k06[-9],
    ## a value overflowing its field
    overflow = sub('0.4950E+05', '**********', k06, fixed = TRUE),
    ## the header declares 8 components but has 7 mapping lines
    header = sub('^(\\s+-1\\s+)7', '\\18', k07),
    ## the last round cut short: refused like any other
    cut = utils::head(k09, -1),
    ## nothing after the header
    header_only = k06[1:7],
    ## no header, and rounds of no components
    no_components = c('       1       0', '       2       0')
  )
  ## the first round that cannot be read, or what is wrong with the header
  why <- c(dropped = 'round 7 declares 12 components, not 16',
           short = 'round 63 has 8 values, not 9',
           no_values = 'round 1 has 0 values, not 6',
           overflow = "round 1 has the value '**********', not a number",
           header = 'its header is not one line giving the number of components',
           cut = 'round 70 has 7 values, not 9',
           header_only = 'it has no round line',
           no_components = 'round 1 declares 0 components')
  ## each edit changes its fixture
  for (x in unreadable[-1])
    expect_false(any(vapply(list(k06, k07, k09), identical, NA, x)))
  for (key in names(unreadable)) {
    dir <- gibbs_dir(unreadable[[key]], key)
    w <- list()
    s <- withCallingHandlers(
      parse_gibbs_results(dir)$samples,
      warning = function(cond) {
        w[[length(w) + 1L]] <<- cond
        invokeRestart('muffleWarning')
      })
    unlink(dir, recursive = TRUE)
    expect_null(s, label = key)
    expect_identical(length(w), 1L, label = key)
    expect_true(length(w) == 1L &&
                  inherits(w[[1]], 'breedR_gibbs_samples_unread'), label = key)
    msg <- paste(vapply(w, conditionMessage, ''), collapse = '')
    expect_true(grepl('were not read, and samples is NULL', msg, fixed = TRUE),
                label = key)
    expect_true(grepl(why[[key]], msg, fixed = TRUE), label = key)
  }
})

test_that("a gibbs_samples with no final line end gives NULL and one warning", {
  ## Written byte by byte, so that the line ends are those given here
  read_bytes <- function(txt) {
    dir <- gibbs_dir(character(0), 'line_end')
    on.exit(unlink(dir, recursive = TRUE))
    writeBin(charToRaw(txt), file.path(dir, 'gibbs_samples'))
    w <- list()
    s <- withCallingHandlers(
      parse_gibbs_results(dir)$samples,
      warning = function(cond) {
        w[[length(w) + 1L]] <<- cond
        invokeRestart('muffleWarning')
      })
    list(samples = s, warnings = w)
  }

  k09 <- fixture('k09')
  for (eol in c('\n', '\r\n')) {
    whole <- paste(k09, collapse = eol)
    expect_match(whole, '0\\.2348E\\+05$')

    ## with its final line end, of either kind, the file is read
    r <- read_bytes(paste0(whole, eol))
    expect_identical(r$samples, by_header(k09))
    expect_length(r$warnings, 0L)

    ## the last number cut to 0.2348E+0, which still reads as a number, so
    ## that the last round has its 9 values; and only the line end missing
    for (txt in c(sub('5$', '', whole), whole)) {
      r <- read_bytes(txt)
      expect_null(r$samples)
      expect_length(r$warnings, 1L)
      expect_true(all(vapply(r$warnings, inherits, NA,
                             'breedR_gibbs_samples_unread')))
      expect_match(paste(vapply(r$warnings, conditionMessage, ''), collapse = ''),
                   'its last line may be cut short', fixed = TRUE)
    }
  }
})

test_that("an empty gibbs_samples gives no samples and no warning", {
  ## What gibbsf90+ leaves with fixed_var, or when it stores no round
  dir <- gibbs_dir(character(0), 'empty')
  on.exit(unlink(dir, recursive = TRUE))
  expect_warning(s <- parse_gibbs_results(dir)$samples, NA)
  expect_null(s)
})
