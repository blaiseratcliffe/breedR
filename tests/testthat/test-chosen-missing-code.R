### The code that breedR chooses for missing responses (#333) ###
context("The code that breedR chooses for missing responses (#333)")

## The options 'missing' and the response columns in the files written for the
## backend, as text
written <- function(data, opt = NULL, fixed = y ~ x, var.ini = list(g = 1)) {
  mf <- build.mf(call('remlf90', fixed = fixed, random = ~ g,
                      data = quote(data)))
  effects <- build.effects(mf, NULL, NULL, NULL, var.ini)
  nt <- ncol(as.matrix(model.response(mf)))
  dir <- tempfile('chosen_code_')
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  write.progsf90(progsf90(mf, weights = NULL, effects, opt = c('sol se', opt),
                          res.var.ini = diag(nt)), dir)
  list(missing = grep('missing', readLines(file.path(dir, 'parameters')),
                      value = TRUE),
       y = as.matrix(read.table(file.path(dir, 'data'),
                                na.strings = character(0),
                                colClasses = 'character'))[, seq_len(nt)])
}

d <- issue40_data()
na <- c(20L, 25L)
zero <- c(30L, 40L, 50L)
## -1 to 1, with NA and responses of 0 if asked for
unit <- d$y - mean(d$y)
unit <- unit / max(abs(unit))
with_y <- function(y, na = NULL, zero = NULL) {
  y[zero] <- 0
  y[na] <- NA
  d$y <- y
  d
}

test_that("the backend can tell NA from every response (#333)", {
  ## BLUPF90+ 2.73 takes a whole number of 32 bits, drops the decimals of any
  ## other and takes 0 without the option
  for (m in c(1e-20, 1e-6, .005, .01, .011, .05, .1, .11, .5, 1, 40, 1e8))
    for (side in c('both', 'positive', 'negative')) {
      label <- paste(side, m)
      y <- signif(m * switch(side, both = unit, positive = abs(unit),
                             negative = -abs(unit)), 7)
      w <- written(with_y(y, na, zero))
      expect_match(w$missing, '^OPTION missing -[0-9]+$', label = label)
      code <- sub('OPTION missing ', '', w$missing)
      expect_true(abs(as.numeric(code)) <= 2147483647, label = label)
      expect_identical(unname(w$y[na]), rep(code, 2), label = label)
      expect_identical(unname(w$y[zero]), rep('0', 3), label = label)
      expect_true(all(abs(as.numeric(w$y[-na]) - as.numeric(code)) > 1),
                  label = label)
    }
})

test_that("a response within -1 to 1 has the code -9 (#333)", {
  for (m in c(.005, .05, .5)) {
    y <- signif(m * unit, 7)
    expect_identical(written(with_y(y, na))$missing, 'OPTION missing -9')
    ## without NA the responses are written as they are
    w <- written(with_y(y, zero = zero))
    expect_identical(w$missing, 'OPTION missing -9')
    expect_equal(as.numeric(w$y), with_y(y, zero = zero)$y)
  }
})

test_that("small traits share a code that is not 0 (#333)", {
  d$y <- signif(.005 * unit, 7)
  d$y2 <- rev(d$y)
  d$y[na] <- NA
  d$y2[zero] <- 0
  w <- written(d, fixed = cbind(y, y2) ~ x, var.ini = list(g = diag(2)))
  expect_identical(w$missing, 'OPTION missing -9')
  expect_identical(which(w$y[, 1] == '-9'), na)
  expect_false(any(w$y[, 2] == '-9'))
  expect_identical(which(w$y[, 2] == '0'), zero)
})

test_that("other responses keep the code they had (#333)", {
  ## without 0 in the range, no option and the default code
  for (sign in c(1, -1)) {
    w <- written(with_y(sign * (.002 + .001 * unit), na))
    expect_length(w$missing, 0)
    expect_identical(unname(w$y[na]), c('0', '0'))
  }
  for (k in list(list(.5, '-9'), list(5, '-99'), list(40, '-999'))) {
    w <- written(with_y(k[[1]] * unit, na))
    expect_identical(w$missing, paste('OPTION missing', k[[2]]))
    expect_identical(unname(w$y[na]), rep(k[[2]], 2))
  }
  ## the user's code comes first
  w <- written(with_y(.005 * unit, na), 'missing -88')
  expect_identical(w$missing, 'OPTION missing -88')
  expect_identical(unname(w$y[na]), c('-88', '-88'))
})

test_that("magnitudes over 1e8 on both sides of 0 stop (#333)", {
  ## The codes go up to 9 digits: the backend reads whole numbers of 32 bits
  for (y in list(replace(1e8 * unit, 1:2, c(-1e8, 5)),
                 replace(1e8 * abs(unit), 1:2, c(1e8, 0)))) {
    w <- written(with_y(y, na))
    expect_identical(w$missing, 'OPTION missing -999999999')
    expect_identical(unname(w$y[na]), rep('-999999999', 2))
    y[1] <- y[1] + sign(y[1])           # 100000001
    expect_error(written(with_y(y, na)), 'Rescale the response')
    expect_error(written(with_y(y)), 'Rescale the response')
  }
  for (m in c(1e12, 5e14)) {
    expect_error(written(with_y(m * unit, na)), 'Rescale the response')
    expect_error(written(with_y(m * abs(unit), zero = zero)),
                 'Rescale the response')
  }
})

test_that("large responses that need no code of breedR do not stop (#333)", {
  for (m in c(1.1e8, 1e12, 5e14)) {
    ## without 0 in the range: the default code
    for (sign in c(1, -1)) {
      w <- written(with_y(sign * m * (unit + 2), na))
      expect_length(w$missing, 0)
      expect_identical(unname(w$y[na]), c('0', '0'))
    }
    ## the user's code
    w <- written(with_y(m * unit, na), 'missing -9')
    expect_identical(w$missing, 'OPTION missing -9')
    expect_identical(unname(w$y[na]), c('-9', '-9'))
  }
})
