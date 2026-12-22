### gibbs_samples whose rounds hold different components (#299) ###
context("gibbs_samples of a chain in which gibbsf90+ drops components (#299)")

## In each stored round gibbsf90+ (ver. 3.24) writes the (co)variances of the
## random effects that are not zero, and the residual ones that start non-zero.
## It can set a trait of a random effect to zero in one round and another trait
## in the next, and the header describes the first stored round only. The
## fixtures issue299_k6_of_8 and issue299_k12_of_16 are two such runs, whole,
## with their parameter files (see index.json): every round holds as many values
## as the header lists, but not of the same components.
gibbs_dir <- function(samples, par) {
  dir <- tempfile('issue299_components_')
  dir.create(dir)
  writeLines(samples, file.path(dir, 'gibbs_samples'))
  writeLines(par, file.path(dir, 'parameters'))
  dir
}
read_run <- function(samples, par) {
  dir <- gibbs_dir(samples, par)
  on.exit(unlink(dir, recursive = TRUE))
  w <- list()
  s <- withCallingHandlers(
    parse_gibbs_results(dir, file.path(dir, 'parameters'))$samples,
    warning = function(cond) {
      w[[length(w) + 1L]] <<- cond
      invokeRestart('muffleWarning')
    })
  list(samples = s, warnings = w)
}
fixture <- function(key, ext)
  readLines(file.path(testdata, paste0('issue299_', key, '.', ext)))

test_that("samples whose rounds hold different components are not returned", {
  ## The fault, from what the program printed for the round (gibbsf90.out), not
  ## from any reader. k6_of_8, round 35: the first G (block) is
  ##   0.44019E+10  -566.12 / -566.12  0.82676E-04, the second 0 but for
  ##   0.24793E-01. Mapping lines 1 and 2 are the second trait of block (effect
  ## 2) and the first of a (effect 3), printed 0.82676E-04 and 0; the round's
  ## first two values are the block's (1,1) and (1,2).
  l <- fixture('k6_of_8', 'gibbs_samples')
  expect_identical(scan(text = l[2:3], quiet = TRUE),
                   c(1, 2, 2, 2, 2, 2, 3, 3, 1, 1))
  at <- grep('^\\s+35\\s+6\\s*$', l)
  expect_equal(scan(text = l[at + 1], quiet = TRUE)[1:2],
               c(0.44019e10, -566.12), tolerance = 1e-3)
  ## k12_of_16, round 9: G(1,3), mapping line 3 (effects 2 and 3, trait 1), is
  ## printed 0, and G(1,4) -1548.9: the third value is the latter
  l <- fixture('k12_of_16', 'gibbs_samples')
  expect_identical(scan(text = l[4], quiet = TRUE), c(3, 2, 3, 1, 1))
  at <- grep('^\\s+9\\s+12\\s*$', l)
  expect_equal(scan(text = l[at + 1], quiet = TRUE)[3], -1548.9, tolerance = 1e-3)

  why <- c(k6_of_8 = 'lists 4 of the 6 (co)variances',
           k12_of_16 = 'lists 9 of the 13 (co)variances')
  for (key in names(why)) {
    r <- read_run(fixture(key, 'gibbs_samples'), fixture(key, 'par'))
    expect_null(r$samples, label = key)
    expect_identical(length(r$warnings), 1L, label = key)
    expect_true(length(r$warnings) == 1L &&
                  inherits(r$warnings[[1]], 'breedR_gibbs_samples_unread'),
                label = key)
    msg <- paste(vapply(r$warnings, conditionMessage, ''), collapse = '')
    expect_true(grepl(why[[key]], msg, fixed = TRUE), label = key)
  }
})

test_that("samples with every component that starts non-zero are returned", {
  ## A parameter file as write.progsf90() lays it out, `G` being the starting
  ## matrices of the random effects by effect numbers. Only which elements are
  ## zero matters here: the other values are not those of the fixtures' runs
  par <- function(G, R)
    c('NUMBER_OF_TRAITS', nrow(R),
      'RANDOM_RESIDUAL VALUES', apply(R, 1, paste, collapse = ' '),
      unlist(lapply(names(G), function(e)
        c('RANDOM_GROUP', e, 'RANDOM_TYPE', 'diagonal', 'FILE', '', '(CO)VARIANCES',
          apply(as.matrix(G[[e]]), 1, paste, collapse = ' ')))),
      'OPTION solution mean')
  D <- diag(c(9000, 4900, 11000)); F3 <- D + 700
  R7 <- D; R7[1, 2] <- R7[2, 1] <- 700
  one <- function(n) stats::setNames(as.list(rep(5, n)), 1 + seq_len(n))
  runs <- list(k06 = par(list('2' = D), D),      # covariances started at 0
               k07 = par(list('2' = D), R7),
               k09 = par(list('2' = F3), D),
               k14 = par(one(13), matrix(5)),    # 13 random effects
               k16 = par(list('2 3' = diag(4) + 1, '18' = diag(2) + 1),
                         diag(2) + 1),
               k21 = par(one(20), matrix(5)))
  for (key in names(runs)) {
    r <- read_run(fixture(key, 'gibbs_samples'), runs[[key]])
    expect_length(r$warnings, 0L)
    expect_identical(ncol(r$samples), as.integer(sub('k', '', key)), label = key)
  }

  ## No random effect; and residual classes (effects 0 and -1) and a threshold
  ## (mapping line of -1), which are not (co)variances of a random effect
  s <- c('      -1       3       4', '    1    0    0    1    1',
         '    2    0    0    1    2', '    3    0    0    2    2',
         '       1       3', '   1.500      0.2000       2.500    ')
  r <- read_run(s, par(list(), diag(2) + 1))
  expect_length(r$warnings, 0L)
  expect_equal(unname(r$samples), matrix(c(1.5, 0.2, 2.5), 1))
  s <- c('      -1       4       4', '    1    2    2    1    1',
         '    2    0    0    1    1', '    3   -1   -1    1    1',
         '    4   -1   -1   -1   -1',
         '       1       4', '   1.500       2.000       3.000       0.900    ')
  r <- read_run(s, par(list('2' = matrix(1)), matrix(5)))
  expect_length(r$warnings, 0L)
  expect_equal(unname(r$samples), matrix(c(1.5, 2, 3, 0.9), 1))
})

test_that("a starting matrix is counted whatever lines its rows are on", {
  ## RENUMF90 writes a (CO)VARIANCES matrix seven numbers to a line: a row of
  ## 14 takes two lines of 7, one of 21 three, and one of 10 lines of 7 and 3
  wrapped <- function(m)
    unlist(apply(m, 1, function(x) tapply(
      formatC(x, digits = 5, width = 13, format = 'f'), (seq_along(x) - 1) %/% 7,
      paste, collapse = ''), simplify = FALSE), use.names = FALSE)
  par <- function(m)
    c('RANDOM_RESIDUAL VALUES', '   1.0000    ', ' RANDOM_GROUP', '     2',
      ' RANDOM_TYPE', ' diagonal     ', ' FILE', '      ', '(CO)VARIANCES',
      wrapped(m), 'OPTION seed 1 2')
  ## A round of g (co)variances of effect 2 and one residual: 1, 2, ..., g + 1
  samples <- function(g) {
    x <- formatC(seq_len(g + 1), digits = 3, width = 12, format = 'f')
    c(sprintf('%8d%8d%8d', -1L, g + 1L, 4L),
      sprintf('%5d%5d%5d%5d%5d', seq_len(g + 1), c(rep(2L, g), 0L),
              c(rep(2L, g), 0L), 1L, 1L),
      sprintf('%8d%8d', 1L, g + 1L),
      unname(tapply(x, (seq_along(x) - 1) %/% 7, paste, collapse = '')))
  }
  ## Every element non-zero: n (n + 1) / 2 of them. And with element (1, n) at
  ## zero, which is on the last line of row 1: one fewer
  starts <- c('10' = 55L, '14' = 105L, '21' = 231L)
  for (n in names(starts)) for (zero in 0:1) {
    m <- diag(as.integer(n)) + 0.2
    if (zero) m[1, ncol(m)] <- m[ncol(m), 1] <- 0
    g <- starts[[n]] - zero
    lab <- paste(n, 'columns,', zero, 'zero')
    expect_identical(max(lengths(strsplit(trimws(wrapped(m)), ' +'))), 7L)
    expect_identical(count_start_covariances(par(m)), g, label = lab)
    r <- read_run(samples(g), par(m))
    expect_identical(length(r$warnings), 0L, label = lab)
    expect_equal(as.vector(r$samples), as.numeric(seq_len(g + 1)), label = lab)
    ## One (co)variance fewer in the header is still refused
    r <- read_run(samples(g - 1L), par(m))
    expect_null(r$samples, label = lab)
    expect_match(paste(vapply(r$warnings, conditionMessage, ''), collapse = ''),
                 sprintf('lists %d of the %d (co)variances', g - 1L, g),
                 fixed = TRUE, label = lab)
  }
})

test_that("samples are not returned when the starting (co)variances cannot be read", {
  ## Never an error, nor a second warning: no block of numbers; numbers run
  ## together; a matrix that is not square; no file
  bad <- list(text = c('(CO)VARIANCES', 'x'),
              run_on = c('(CO)VARIANCES', '9000.0-700.00', '-700.00 4900.0'),
              not_square = c('(CO)VARIANCES', '1 2 3', '2 1 3'))
  for (key in names(bad)) {
    r <- read_run(fixture('k07', 'gibbs_samples'), bad[[key]])
    expect_null(r$samples, label = key)
    expect_identical(length(r$warnings), 1L, label = key)
    expect_true(all(vapply(r$warnings, inherits, NA,
                           'breedR_gibbs_samples_unread')), label = key)
  }
  dir <- gibbs_dir(fixture('k07', 'gibbs_samples'), character(0))
  on.exit(unlink(dir, recursive = TRUE))
  expect_warning(
    s <- parse_gibbs_results(dir, file.path(dir, 'renf90.par'))$samples,
    'could not be read from .*renf90\\.par',
    class = 'breedR_gibbs_samples_unread')
  expect_null(s)
})

test_that("the starting (co)variances are counted in a renf90.par as in parameters", {
  ## As RENUMF90 writes it: headings and numbers indented, blanks after them
  par <- c('RANDOM_RESIDUAL VALUES',
           '   6.0000       2.0000    ', '   2.0000       4.0000    ',
           ' RANDOM_GROUP', '     2', ' RANDOM_TYPE', ' diagonal     ', ' FILE',
           '                         ', '(CO)VARIANCES',
           '   6.0000       2.0000       0.0000    ',
           '   2.0000       4.0000      0.40000    ',
           '   0.0000      0.40000      0.60000    ')
  expect_identical(count_start_covariances(par), 5L)
  expect_identical(count_start_covariances(c(par, 'OPTION seed 5 7')), 5L)
  expect_identical(count_start_covariances(par[1:3]), 0L)
  ## Exponents as R writes them in parameters, and as Fortran does
  expect_identical(count_start_covariances(
    c('(CO)VARIANCES', '5e+09 -0.05', '-0.05 5e-11',
      '(CO)VARIANCES', '  0.50000E+10  0.0000    ', '   0.0000      0.50000E-10')), 5L)
})
