### NA in the response together with an option 'missing' of the user (#332) ###
context("NA in the response beside a user's option 'missing' (#332)")

## The options 'missing', the response columns and the starting variances in the
## files written for the backend. The response is read as text, so that a
## written NA, where the backend stops reading, is seen as such.
read_files <- function(pf90) {
  dir <- tempfile('missing_option_')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  write.progsf90(pf90, dir)
  par <- readLines(file.path(dir, 'parameters'))
  y <- read.table(file.path(dir, 'data'), na.strings = character(0),
                  colClasses = 'character')
  start <- function(x)
    unname(as.matrix(read.table(text = par[grep(x, par, fixed = TRUE) +
                                             seq_len(pf90$parameter$ntraits)])))
  list(missing = grep('^OPTION +missing', par, value = TRUE), y = y,
       residual = start('RANDOM_RESIDUAL'), random = start('(CO)VARIANCES'))
}
written <- function(data, opt, fixed = y ~ x, var.ini = list(g = 1)) {
  mf <- build.mf(call('remlf90', fixed = fixed, random = ~ g,
                      data = quote(data)))
  effects <- build.effects(mf, NULL, NULL, NULL, var.ini)
  read_files(progsf90(mf, weights = NULL, effects, opt = c('sol se', opt),
                      res.var.ini = diag(ncol(as.matrix(model.response(mf))))))
}
## The same for a call to remlf90(), which stops where it writes its files
written_by_remlf90 <- function(...) {
  pf90 <- local({
    local_mocked_bindings(
      check_progsf90 = function(...) TRUE,
      write.progsf90 = function(pf90, dir)
        stop(structure(class = c('files', 'error', 'condition'),
                       list(message = 'files', call = NULL, pf90 = pf90))))
    tryCatch(suppressMessages(remlf90(...)), files = function(e) e$pf90)
  })
  read_files(pf90)
}

d <- issue40_data()
na <- c(20L, 25L)
d$y[na] <- NA
observed <- d$y[-na]

test_that("NA responses are written as the user's code (#332)", {
  expect_true(min(observed) > 0)
  ## The code that BLUPF90+ 2.73 prints for each option, and the number of
  ## lines 'OPTION missing' given: breedR adds none of its own
  for (k in list(list('missing -99', '-99', 1),
                 list('  missing   -9.9d1', '-99', 1),
                 list('missing -9.9E+1 # comment', '-99', 1),
                 list('missing -99.9', '-99', 1),
                 list(c('missing -99', 'missing -88'), '-99', 2),
                 list(c('maxrounds 5\nOPTION missing -99', 'missing -88'),
                      '-99', 2),
                 ## with a tab it is not the option for the backend
                 list(c('missing\t-88', 'missing -99'), '-99', 2),
                 list('missing 0.3', '0', 1),
                 list(c('missing', 'missing -99'), '0', 2))) {
    w <- written(d, k[[1]])
    expect_identical(w$y[na, 1], rep(k[[2]], 2), label = toString(k[[1]]))
    expect_false(any(w$y[-na, 1] == 'NA'))
    expect_equal(as.numeric(w$y[-na, 1]), observed)
    expect_length(w$missing, k[[3]])
  }
})

test_that("each trait has the user's code for its NA responses (#332)", {
  d$y2[4] <- -99
  d$y2[25] <- NA
  w <- written(d, 'missing -99', cbind(y, y2) ~ x, list(g = diag(2)))
  expect_identical(which(w$y[, 1] == '-99'), na)
  expect_identical(which(w$y[, 2] == '-99'), c(4L, 25L))
  expect_false(any(w$y == 'NA'))
})

test_that("an option that only holds the text is not a code (#332)", {
  ## each of them is read by the backend as no option 'missing'
  others <- c('se_covar_function missing_h2 G_2_2_1_1/(G_2_2_1_1+R_1_1)',
              'SNP_file geno_missing.txt', 'MISSING -88', 'missing\t-88',
              'missing-88', 'missingx -88', 'maxrounds 5\nmissing -88')
  centred <- d
  centred$y <- d$y - mean(observed)
  code <- pf90_code_missing(centred$y)
  expect_true(code < min(centred$y, na.rm = TRUE))
  for (opt in others) {
    expect_identical(written(d, opt)$y[na, 1], c('0', '0'), label = opt)
    w <- written(centred, opt)
    expect_identical(w$y[na, 1], rep(as.character(code), 2), label = opt)
    expect_true(paste('OPTION missing', code) %in% w$missing, label = opt)
  }
})

test_that("NA beside a code that is not a whole number stops (#332)", {
  full <- d
  full$y[na] <- 15
  for (opt in c('missing NA', 'missing abc', 'missing 9999999999',
                'missing -1e20', 'missing 2*5')) {
    expect_error(written(d, opt), 'cannot be read as a whole number')
    ## without NA the option is written as given
    w <- written(full, opt)
    expect_identical(w$missing, paste('OPTION', opt))
    expect_equal(as.numeric(w$y[, 1]), full$y)
  }
})

test_that("starting variances leave out what the data file has coded (#332)", {
  ## 300 offspring of 30 sires, with responses of -99, of -88 and NA
  d$self <- 31:330
  d$y[1:6] <- -99
  d$y[7:9] <- -88
  ped <- data.frame(self = 1:330, sire = c(rep(NA, 30), d$g),
                    dam = NA_integer_)
  ## half the variance of the responses that are not equal to the code, which
  ## is how breedR starts every variance by default, to 2 digits
  start <- function(code)
    signif(var(d$y[!d$y %in% as.numeric(code)], na.rm = TRUE) / 2, 2)
  expect_length(unique(c(start('-99'), start('-88'), start('-999'))), 3)

  ## The option is read from the argument for the starting values, and with
  ## those that breedR adds for the data file
  for (k in list(list('missing -99', '-99'),
                 list(c('missing -88', 'missing -99'), '-88'),
                 list(c('maxrounds 5\nOPTION missing -88', 'missing -99'),
                      '-88'),
                 list(c('missing -99', 'sol se', 'method VCE', 'missing -88',
                        'missing -99'), '-99'),
                 ## no option for the backend: breedR gives its own code
                 list('MISSING -99', '-999'),
                 list(NULL, '-999')))
    for (method in c('ai', 'em')) {
      label <- paste(toString(k[[1]]), method)
      w <- written_by_remlf90(y ~ x, random = ~ g, data = d, method = method,
                              progsf90.options = k[[1]])
      expect_identical(w$y[na, 1], rep(k[[2]], 2), label = label)
      expect_identical(w$y[1:9, 1], rep(c('-99', '-88'), c(6, 3)))
      expect_equal(c(w$residual), start(k[[2]]), label = label)
      expect_equal(c(w$random), start(k[[2]]), label = label)
      ## with a genetic effect, for which breedR adds an option at the end
      w <- written_by_remlf90(y ~ x, data = d, method = method,
                              genetic = list(model = 'add_animal',
                                             pedigree = ped, id = 'self'),
                              progsf90.options = k[[1]])
      expect_identical(w$y[na, 1], rep(k[[2]], 2), label = label)
      expect_equal(c(w$residual), start(k[[2]]), label = label)
      expect_equal(c(w$random), start(k[[2]]), label = label)
    }
})

test_that("traits observed apart start uncorrelated with a code too (#332)", {
  d$y[1:150] <- -99
  d$y2[151:300] <- -99
  w <- written_by_remlf90(cbind(y, y2) ~ x, random = ~ g, data = d,
                          progsf90.options = 'missing -99')
  ## no record has both traits: their residual covariance starts at 0 (#71)
  expect_equal(w$residual,
               diag(signif(c(var(d$y[151:300]), var(d$y2[1:150])) / 2, 2)))
})
