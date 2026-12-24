### The code for missing in fits with a categorical trait (#355, #345) ###
context("The code for missing in fits with a categorical trait (#355, #345)")

## No program is run. The manual of GIBBSF90+ says of categorical traits: "phenotypes equal to
## 0 are considered missing. Therefore, categories should be numbered from 1. OPTION missing
## will not work." The files are read here by that rule, and by the one for the code: that of
## the first line 'OPTION missing', or 0.
gibbs_files <- function(...) {
  bin <- breedR_workdir('bin_355_')
  on.exit(unlink(bin, recursive = TRUE))
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'))
  real_write <- write.progsf90
  local_mocked_bindings(write.progsf90 = function(pf90, dir) {
    real_write(pf90, dir)
    stop(structure(class = c('written', 'error', 'condition'), list(
      message = 'written', call = NULL, files = list(par = readLines(file.path(dir, 'parameters')),
                                                     data = utils::read.table(file.path(dir, 'data'))))))
  }, .package = 'breedR')
  tryCatch(suppressMessages(gibbsf90(..., random = ~ bl, breedR.bin = bin, n_samples = 10L)), written = function(e) e$files)
}
code_of <- function(files) {
  x <- grep('^OPTION missing ', files$par, value = TRUE)
  if (length(x)) as.numeric(strsplit(x[1L], ' +')[[1]][3L]) else 0
}
no_option <- function(files) files$par[!grepl('^OPTION missing', files$par)]
## The messages of the warnings that a call gives
warnings_of <- function(call) {
  w <- character()
  withCallingHandlers(call, warning = function(c) {
    w <<- c(w, conditionMessage(c))
    invokeRestart('muffleWarning')
  })
  w
}

d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))   # 208 records, all observed
d$o <- as.integer(cut(d$phe_X, stats::quantile(d$phe_X, 0:3 / 3), include.lowest = TRUE))   # categories 1, 2, 3
d$b <- 1L + (d$phe_X > mean(d$phe_X))                         # categories 1, 2
d$b01 <- d$b - 1L                                            # the same coded 0, 1
d$y <- d$phe_X - 14                                           # both signs, no zero
i <- c(3, 7, 11, 15, 20, 25)
z <- c(5, 50, 90)
put <- function(column, rows, value, x = d) { x[[column]][rows] <- value; x }
start <- function(k) list(bl = diag(.3, k), residuals = diag(1, k))
yo <- cbind(y, o) ~ gg

## The two traits as the program reads them: with `missing` where it finds its code
expect_read <- function(files, y, o) {
  expect_identical(code_of(files), 0)
  expect_identical(which(files$data[[2]] == 0), which(is.na(o)))
  expect_identical(files$data[[2]][!is.na(o)], as.integer(o[!is.na(o)]))
  expect_identical(which(files$data[[1]] == 0), which(is.na(y)))
  expect_true(all(abs(files$data[[1]] - y) < 1e-14, na.rm = TRUE))
}

test_that("a missing response of a categorical trait gets the code 0 beside a linear trait of both signs (#355)", {
  dn <- put('o', i, NA)
  expect_read(gibbs_files(yo, data = dn, cat = c(0, 3), var.ini = start(2)), d$y, dn$o)
  ## missing in both traits, and in the same record
  dn <- put('y', c(3, 40), NA, dn)
  expect_read(gibbs_files(yo, data = dn, cat = c(0, 3), var.ini = start(2)), dn$y, dn$o)
  ## cat given as an option; the program follows its first line
  expect_read(gibbs_files(yo, data = dn, progsf90.options = c('cat 0 3', 'cat 0 0'), var.ini = start(2)), dn$y, dn$o)
})

test_that("the code 0 and the observations follow the columns of the response (#355)", {
  dz <- put('o', i, NA, put('y', z, 0))
  ## the categorical trait first: its column is the first of the data file
  files <- gibbs_files(cbind(o, y) ~ gg, data = dz, cat = c(3, 0), var.ini = start(2))
  files$data[1:2] <- files$data[2:1]
  expect_read(files, dz$y, dz$o)
  ## two categorical traits beside a linear one, which stands between them
  dz <- put('b', 40:42, NA, dz)
  files <- gibbs_files(cbind(o, y, b) ~ gg, data = dz, cat = c(3, 0, 2), var.ini = start(3))
  expect_identical(code_of(files), 0)
  expect_identical(files$data[[1]], ifelse(is.na(dz$o), 0L, dz$o))
  expect_identical(files$data[[3]], ifelse(is.na(dz$b), 0L, dz$b))
  expect_identical(which(files$data[[2]] == 0), integer(0))
  expect_true(all(abs(files$data[[2]] - dz$y) < 1e-14))
})

test_that("zeros of the linear trait stay observations when the code becomes 0 (#355)", {
  dz <- put('o', i, NA, put('y', z, 0))
  files <- gibbs_files(yo, data = dz, cat = c(0, 3), var.ini = start(2))
  expect_read(files, dz$y, dz$o)
  ## large enough not to be 0 in single precision, where the program compares
  expect_true(all(files$data[[1]][z] > 2^-126 & files$data[[1]][z] < 1e-14))
  ## the user says that 0 is missing: it is
  files <- gibbs_files(yo, data = dz, cat = c(0, 3), var.ini = start(2), progsf90.options = 'missing 0')
  expect_identical(which(files$data[[1]] == 0), as.integer(z))
})

test_that("a categorical trait alone with negative (censored) values and NA gets the code 0 (#355)", {
  dc <- put('o', i, NA, put('o', 40:43, -d$o[40:43]))
  files <- gibbs_files(o ~ gg, data = dc, cat = 3, var.ini = start(1), progsf90.options = 'censored 1')
  expect_identical(code_of(files), 0)
  expect_identical(files$data[[1]], ifelse(is.na(dc$o), 0L, dc$o))
})

test_that("a code of the user gives the files of the same data with NA (#355)", {
  same_as_na <- function(f, with, cat, option) {
    k <- length(cat)
    ref <- gibbs_files(f, data = with(NA), cat = cat, var.ini = start(k), progsf90.options = 'missing 0')
    files <- gibbs_files(f, data = with(as.numeric(sub('missing ', '', option))), cat = cat, var.ini = start(k),
                         progsf90.options = option)
    expect_identical(code_of(files), 0)
    expect_equal(files$data, ref$data)
    expect_identical(no_option(files), no_option(ref))
  }
  for (option in c('missing -99', 'missing 9', 'missing -99.0')) {
    same_as_na(o ~ gg, function(v) put('o', i, v), 3, option)
    same_as_na(b ~ gg, function(v) put('b', i, v), 2, option)
    same_as_na(cbind(b, o) ~ gg, function(v) put('b', 40:42, v, put('o', i, v)), c(2, 3), option)
    ## coded in the linear trait too, and NA beside the code
    same_as_na(yo, function(v) put('y', 40:42, v, put('o', i, v, put('o', 60, NA))), c(0, 3), option)
  }
})

test_that("a 0 of a categorical trait is missing, as NA is (#345)", {
  for (option in list(NULL, 'missing -99')) {
    same <- function(f, column, cat, ...) {
      files <- list()
      expect_length(warnings_of(files[[1]] <- gibbs_files(f, data = put(column, i, 0), cat = cat, progsf90.options = option, ...)), 1)
      files[[2]] <- gibbs_files(f, data = put(column, i, NA), cat = cat, progsf90.options = option, ...)
      expect_identical(code_of(files[[1]]), 0)
      expect_identical(files[[1]]$data, files[[2]]$data)
      expect_identical(no_option(files[[1]]), no_option(files[[2]]))
    }
    ## with the default initial variances as well
    same(o ~ gg, 'o', 3)
    same(b ~ gg, 'b', 2, var.ini = start(1))
    same(yo, 'o', c(0, 3))
  }
})

test_that("gibbsf90() warns of the zeros of a categorical trait, with their number (#345)", {
  expect_identical(c(sum(d$phe_X <= mean(d$phe_X)), nrow(d)), c(109L, 208L))   # the zeros, by hand
  of <- function(f, x, cat, option = NULL) warnings_of(gibbs_files(f, data = x, cat = cat, progsf90.options = option,
                                                                   var.ini = start(max(1, length(cat)))))
  text <- function(counts) paste0('Responses of 0 in a categorical trait are missing, and are left out of the fit: ', counts,
    '. Categories are numbered from 1: if 0 is a category, as in a trait coded 0 and 1, add 1 to the trait. ',
    'If it stands for a missing response, NA gives no warning.')
  ## whatever the code
  for (option in list(NULL, 'missing 0', 'missing -99'))
    expect_identical(of(b01 ~ gg, d, 2, option), text("109 of 208 in 'b01'"))
  expect_identical(of(b01 ~ gg, d, NULL, 'cat 2'), text("109 of 208 in 'b01'"))
  ## not the NA, nor the values equal to the code of the user
  zeros <- which(d$b01 == 0)
  x <- put('b01', zeros[1:2], NA, put('b01', zeros[3], -99))
  expect_identical(of(b01 ~ gg, x, 2, 'missing -99'), text("106 of 208 in 'b01'"))
  ## one warning for two traits, and only the traits with zeros; the zeros of a linear trait are none
  x <- put('o', i, 0, put('y', z, 0))
  expect_identical(of(cbind(b01, o) ~ gg, x, c(2, 3)), text("109 of 208 in 'b01', 6 of 208 in 'o'"))
  expect_identical(of(cbind(b, o) ~ gg, x, c(2, 3)), text("6 of 208 in 'o'"))
  expect_identical(of(yo, x, c(0, 3)), text("6 of 208 in 'o'"))
  ## each count under its own name, whatever the order of the columns
  expect_identical(of(cbind(o, b01) ~ gg, x, c(3, 2)), text("6 of 208 in 'o', 109 of 208 in 'b01'"))
  expect_identical(of(cbind(o, y, b01) ~ gg, x, c(3, 0, 2)), text("6 of 208 in 'o', 109 of 208 in 'b01'"))
  ## cat among the genomic options. No program reads the SNP file here
  snp <- tempfile()
  on.exit(unlink(snp))
  writeLines('', snp)
  ped <- globulus[, c('self', 'dad', 'mum')]
  expect_identical(warnings_of(gibbs_files(b01 ~ gg, data = d, var.ini = list(bl = .3, residuals = 1),
                                           genetic = list(model = 'add_animal', pedigree = ped, id = 'self', var.ini = 1),
                                           genomic = list(snp_file = snp, extra_options = 'cat 2'))),
                   text("109 of 208 in 'b01'"))
  ## with the default initial variances one category is left, and the call stops after the
  ## warning, as it does with NA
  stop_of <- function(x) tryCatch(gibbs_files(b01 ~ gg, data = x, cat = 2), error = conditionMessage)
  expect_identical(warnings_of(ans <- stop_of(d)), text("109 of 208 in 'b01'"))
  expect_identical(ans, 'Trait 1 is constant.')
  expect_identical(stop_of(put('b01', zeros, NA)), 'Trait 1 is constant.')
  ## a column without a name
  expect_identical(of(cbind(y, o + 0) ~ gg, x, c(0, 3)), text('6 of 208 in trait 2'))
  expect_identical(of(cbind(y + 0, o + 0) ~ gg, x, c(0, 3)), text('6 of 208 in trait 2'))
})

test_that("gibbsf90() gives no such warning for NA, categories from 1, or linear traits (#345)", {
  none <- function(...) expect_identical(warnings_of(gibbs_files(...)), character(0))
  none(b ~ gg, data = put('b', i, NA), cat = 2)
  none(b ~ gg, data = put('b', i, -99), cat = 2, progsf90.options = 'missing -99')
  none(cbind(b, o) ~ gg, data = d, cat = c(2, 3))
  none(yo, data = put('y', z, 0, put('o', i, NA)), cat = c(0, 3))
  none(y ~ gg, data = put('y', z, 0))
  none(y ~ gg, data = put('y', z, 0), cat = 0, progsf90.options = 'missing 0')
})

test_that("a categorical trait without any response gives the warnings of other fits once", {
  w <- warnings_of(tryCatch(gibbs_files(o ~ gg, data = put('o', TRUE, NA), cat = 3, var.ini = start(1)),
                            error = conditionMessage))
  expect_identical(sum(grepl('no non-missing arguments to min', w)), 1L)
})

test_that("other fits keep the code and the data that they had", {
  kept <- function(files, option, ...) {
    expect_identical(grep('^OPTION missing', files$par, value = TRUE), option)
    expect_equal(unname(as.list(files$data[seq_along(list(...))])), list(...))
  }
  coded <- function(x) ifelse(is.na(x), -99, x)
  dy <- put('y', i, NA, put('y', z, 0))
  ## no categorical trait
  kept(gibbs_files(y ~ gg, data = dy, var.ini = start(1)), 'OPTION missing -99', coded(dy$y))
  kept(gibbs_files(yo, data = put('o', i, NA), cat = c(0, 0), var.ini = start(2)), 'OPTION missing -99', d$y, coded(put('o', i, NA)$o))
  ## a categorical trait without missing values
  kept(gibbs_files(yo, data = dy, cat = c(0, 3), var.ini = start(2)), 'OPTION missing -99', coded(dy$y), d$o)
  kept(gibbs_files(o ~ gg, data = d, cat = 3, var.ini = start(1), progsf90.options = 'missing -99'), 'OPTION missing -99', d$o)
  ## the code is 0 already
  kept(gibbs_files(o ~ gg, data = put('o', i, NA), cat = 3, var.ini = start(1)), character(0), ifelse(is.na(put('o', i, NA)$o), 0, d$o))
  kept(gibbs_files(cbind(phe_X, o) ~ gg, data = put('o', i, NA), cat = c(0, 3), var.ini = start(2)), character(0),
       d$phe_X, ifelse(is.na(put('o', i, NA)$o), 0, d$o))
})

## Files as RENUMF90 writes them: a linear trait, a categorical one, and one effect
renum_fit <- function(o, y = c(-1.5, 0, 2.5, 3.5), prep = NULL, ..., columns = '    1    2', text = NULL) {
  dir <- breedR_workdir('renum_355_')
  bin <- breedR_workdir('bin_355_')
  old <- breedR.getOption('breedR.bin')
  on.exit({
    breedR.setOption('breedR.bin', old)
    unlink(c(dir, bin), recursive = TRUE)
  })
  breedR.setOption('breedR.bin', bin)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'))
  par <- c('DATAFILE', ' renf90.dat', 'NUMBER_OF_TRAITS', '           2', 'NUMBER_OF_EFFECTS', '           1',
           'OBSERVATION(S)', columns, 'WEIGHT(S)', ' ',
           'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]', '  3  3         2 cross ',
           'RANDOM_RESIDUAL VALUES', '   1.0000       0.0000    ', '   0.0000       1.0000    ', prep)
  writeLines(par, file.path(dir, 'renf90.par'))
  ## `text`: a column that no effect uses, written byte by byte
  writeLines(paste('', y, o, c(1, 2, 1, 2), text), file.path(dir, 'renf90.dat'), useBytes = TRUE)
  renum <- list(par_file = file.path(dir, 'renf90.par'), par_content = par, dir = dir, md5 = renum_md5(par, dir))
  local_mocked_bindings(system2 = function(...) stop('GIBBSF90+ was run'), .package = 'base')
  tryCatch(gibbsf90_from_renum(renum, ...), error = conditionMessage)
}
ran <- 'GIBBSF90+ was run'

test_that("gibbsf90_from_renum() stops at missing values of a categorical trait under another code (#355)", {
  stops <- function(...) expect_match(renum_fit(...), 'Trait 2 is categorical and has missing values.*without the option .missing.')
  coded <- c(1, -99, 3, 2)
  stops(coded, prep = 'OPTION missing -99', cat = c(0, 3))
  ## the option, or cat, given only to the fit, or cat given to renumf90()
  stops(coded, cat = c(0, 3), progsf90.options = 'missing -99')
  stops(coded, prep = c('OPTION cat 0 3', 'OPTION missing -99'))
  stops(coded, prep = 'OPTION missing -99', progsf90.options = 'cat 0 3')
  ## the program follows the first code
  stops(coded, prep = 'OPTION missing -99', cat = c(0, 3), progsf90.options = 'missing 0')
  ## 0, which is no category, is not left out either (#345)
  stops(c(1, 0, 3, 2), cat = c(0, 3), progsf90.options = 'missing -99')
})

test_that("gibbsf90_from_renum() names the categorical traits that have missing values (#355)", {
  stops <- function(traits, ...) expect_match(renum_fit(..., prep = 'OPTION missing -99'), paste0('^', traits, ' categorical and ha'))
  ## the categorical trait first: it is read in the column that OBSERVATION(S) gives
  stops('Trait 1 is', c(1, -99, 3, 2), cat = c(3, 0), columns = '    2    1')
  ## two categorical traits
  stops('Trait 2 is', c(1, -99, 3, 2), y = c(1, 2, 1, 2), cat = c(2, 3))
  stops('Trait 1 is', c(1, 2, 3, 2), y = c(1, -99, 1, 2), cat = c(2, 3))
  stops('Trait 2 is', c(1, 2, 3, 2), y = c(1, -99, 1, 2), cat = c(3, 2), columns = '    2    1')
  stops('Traits 1 and 2 are', c(1, -99, 3, 2), y = c(1, 0, 1, 2), cat = c(2, 3))
})

test_that("the stop asks for NA in place of the code in every trait, and prints the code (#355)", {
  says <- function(code) {
    ans <- renum_fit(c(1, code, 3, 2), y = c(-1.5, 0, code, 3.5), prep = paste('OPTION missing', code), cat = c(0, 3))
    expect_match(ans, paste0("the code of the option 'missing' is ", code, '.'), fixed = TRUE)
    expect_match(ans, paste0("without the option 'missing', with every value equal to ", code, ', in every trait, as NA.'),
                 fixed = TRUE)
  }
  says('-99')
  ## not as -1e+05
  says('-100000')
})

## RENUMF90 copies the text of a number: a comma can follow it, and its exponent can be a D
test_that("gibbsf90_from_renum() reads the values of a categorical trait in the forms that RENUMF90 writes (#355)", {
  fit <- function(o, ...) renum_fit(o, prep = 'OPTION missing -99', cat = c(0, 3), ...)
  for (o in list(c('1,', '2,', '3,', '2,'), c('1D+00', '2d0', '3.D0', '+2D+00,'))) {
    expect_identical(warnings_of(ans <- fit(o)), character(0))
    expect_identical(ans, ran)
  }
  ## the code and 0 in those forms are still missing
  for (value in c('-99,', '-9.9D+01', '-99d0,', '0,', '0D+00')) {
    expect_identical(warnings_of(ans <- fit(c('1,', value, '3D0', '2,'))), character(0))
    expect_match(ans, '^Trait 2 is categorical and has missing values')
  }
  expect_match(renum_fit(c('1,', '-99,', '3,', '2,'), prep = 'OPTION missing -99', cat = c(3, 0), columns = '    2    1'),
               '^Trait 1 is categorical and has missing values')
})

## A column of fields_passed can hold text in any encoding: here Latin-1, which is not valid UTF-8
test_that("gibbsf90_from_renum() reads a data file with text that is not UTF-8 (#355)", {
  latin1 <- rawToChar(as.raw(c(0x63, 0x61, 0x66, 0xe9)))   # cafe, with an accent
  fit <- function(o, ...) renum_fit(o, prep = 'OPTION missing -99', text = latin1, ...)
  expect_identical(fit(c(1, 2, 3, 2), cat = c(0, 3)), ran)
  expect_match(fit(c(1, -99, 3, 2), cat = c(0, 3)), '^Trait 2 is categorical and has missing values')
  expect_match(fit(c(1, -99, 3, 2), cat = c(3, 0), columns = '    2    1'), '^Trait 1 is categorical and has missing values')
})

test_that("the stop asks for the observed zeros of a linear trait as 1e-20 (#355)", {
  ans <- renum_fit(c(1, -99, 3, 2), prep = 'OPTION missing -99', cat = c(0, 3))
  expect_match(ans, 'if zeros of a linear trait are observations, give them as 1e-20, as gibbsf90() writes them.', fixed = TRUE)
  ## a constant can turn other values into 0, and changes a model without a mean
  expect_false(grepl('constant', ans))
})

test_that("gibbsf90_from_renum() runs the other fits as before (#355)", {
  expect_identical(renum_fit(c(1, 0, 3, 2), cat = c(0, 3)), ran)
  expect_identical(renum_fit(c(1, 2, 3, 2), prep = 'OPTION missing -99', cat = c(0, 3)), ran)
  expect_identical(renum_fit(c(1, 2, 3, 2), y = c(-1.5, 0, -99, 3.5), prep = 'OPTION missing -99', cat = c(0, 3)), ran)
  expect_identical(renum_fit(c(1, -99, 3, 2), prep = 'OPTION missing -99'), ran)
  expect_identical(renum_fit(c(1, -99, 3, 2), prep = 'OPTION missing -99', cat = c(0, 0)), ran)
  ## the values of the linear trait, first or second, are not looked at
  expect_identical(renum_fit(c(1, 2, 3, 2), y = c(-1.5, 0, -99, 3.5), prep = 'OPTION missing -99', cat = c(3, 0),
                             columns = '    2    1'), ran)
})
