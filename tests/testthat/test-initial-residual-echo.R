### The backend's echo of the initial residual (co)variance matrix (#265) ###
context("Echo of the initial residual (co)variance matrix (#265)")

## BLUPF90+ echoes the residual matrix of the parameter file in Fortran G12.5
## fields with no blank between them, so a negative value in E notation runs
## into the value before it: '0.50000E-01-0.50000E-01'. The fixtures
## inst/testdata/issue265_*.{log,sol,par} are BLUPF90+ 2.73 fits with traits=
## (see index.json); .par is the parameter file breedR wrote for each.

## The data of the fixtures: the issue's, and the same scaled by 0.3
issue265_data <- function(scale = 1) {
  set.seed(2); n <- 300
  d <- data.frame(fam = factor(sample(1:30, n, TRUE)))
  fe <- rnorm(30)
  d$y1 <- fe[d$fam] + rnorm(n); d$y2 <- 0.5 * fe[d$fam] + rnorm(n); d$y3 <- rnorm(n)
  d[c('y1', 'y2', 'y3')] <- scale * d[c('y1', 'y2', 'y3')]
  d
}

## n rows of numbers after the line `heading` of a parameter file or of the
## backend's output, split on blanks (the parameter file and the backend's
## estimates and S.E. separate their values by blanks)
rows_after <- function(x, heading, n) {
  at <- grep(heading, x, fixed = TRUE)[1]
  do.call(rbind, lapply(strsplit(trimws(x[at + seq_len(n)]), ' +'), as.numeric))
}

## The rows of the inverse AI matrix, by hand: a row for each (co)variance
## whose initial value is not 0, lower triangle by columns
names_from_start <- function(component, start, traits) {
  ans <- character()
  for (j in seq_along(traits)) for (i in j:length(traits))
    if (start[i, j] != 0)
      ans <- c(ans, if (i == j) paste0(component, '.', traits[i])
               else paste0(component, '.', traits[j], '_', component, '.', traits[i]))
  ans
}

## The checks of a fixture: the fit is returned, and each row of its inverse
## AI matrix is named for the component and trait pair it belongs to, as the
## parameter file and the backend's own S.E. say. The fixture is parsed as
## remlf90() parses it: the initial family matrix is the one of the parameter
## file (the y3 entries of a family effect restricted to y1 and y2 are 0).
check_fixture <- function(key, scale, echo_line) {
  traits <- c('y1', 'y2', 'y3')
  out <- readLines(file.path(testdata, paste0(key, '.log')))
  par <- readLines(file.path(testdata, paste0(key, '.par')))
  ## the premise: the backend ran the values together
  at <- grep('Residual (co)variance Matrix', out, fixed = TRUE)
  expect_identical(out[at + 1L], echo_line)
  G0 <- rows_after(par, '(CO)VARIANCES', 3)
  R0 <- rows_after(par, 'RANDOM_RESIDUAL VALUES', 3)
  expected <- c(names_from_start('fam', G0, traits),
                names_from_start('resid', R0, traits))
  ## as many as the backend counts
  expect_identical(length(expected), as.integer(sub('.*=', '', grep(
    '# free parameters=', out, value = TRUE))))
  data <- issue265_data(scale)
  mc <- call('remlf90', fixed = quote(cbind(y1, y2, y3) ~ 1),
             random = ~ fam, data = quote(data))
  mf <- build.mf(mc)
  effects <- build.effects(mf, NULL, NULL, NULL, list(fam = G0),
                           traits = list(fam = c(y1 = TRUE, y2 = TRUE, y3 = FALSE)))
  fit <- parse_results(file.path(testdata, paste0(key, '.sol')), effects,
                       mf, out, 'ai', quote(remlf90()))
  invAI <- fit$reml$invAI
  expect_identical(rownames(invAI), expected)
  expect_identical(colnames(invAI), expected)
  ## each row at its trait pair: its S.E. is the one the backend prints there
  seG <- rows_after(out, 'SE for G', 3)
  seR <- rows_after(out, 'SE for R', 3)
  pos <- function(nm) match(sub('^[a-z]+\\.', '', strsplit(nm, '_')[[1]]), traits)
  for (nm in expected) {
    ij <- pos(nm); if (length(ij) == 1L) ij <- c(ij, ij)
    se <- if (startsWith(nm, 'fam.')) seG else seR
    expect_equal(sqrt(invAI[nm, nm]), se[ij[1], ij[2]], tolerance = 1e-4,
                 info = nm)
  }
  fit
}

test_that("a fit with traits= whose echo runs a negative value into the one before it is returned, its inverse AI matrix named (#265)", {
  ## The issue's model: residual start 0.05 and -0.05 off the diagonal of the
  ## first row, family effect on y1 and y2
  fit <- check_fixture('issue265_traits_ai', 1,
                       '  1.0000     0.50000E-01-0.50000E-01')
  expect_identical(rownames(fit$reml$invAI),
                   c('fam.y1', 'fam.y2', 'resid.y1', 'resid.y1_resid.y2',
                     'resid.y1_resid.y3', 'resid.y2', 'resid.y3'))
})

test_that("an echo with every row run together is read as well (#265)", {
  ## residual start 0.08 on the diagonal and -0.02 off it: every value in E
  ## notation, every row run together
  fit <- check_fixture('issue265_rows_ai', 0.3,
                       ' 0.80000E-01-0.20000E-01-0.20000E-01')
  expect_identical(length(rownames(fit$reml$invAI)), 8L)
})

## The echo block of a log
echo_of <- function(out) {
  at <- grep('Residual (co)variance Matrix', out, fixed = TRUE)
  extract_block(at + 1L, out)
}

test_that("the echo is read as the values of the parameter file, each at its trait pair (#265)", {
  for (key in c('issue265_traits_ai', 'issue265_rows_ai')) {
    out <- readLines(file.path(testdata, paste0(key, '.log')))
    par <- readLines(file.path(testdata, paste0(key, '.par')))
    echo <- echo_of(out)
    ## splitting on blanks cannot read it
    expect_error(suppressWarnings(parse.txtmat(echo)), 'square matrix')
    expect_identical(parse_residual_echo(echo, 3),
                     rows_after(par, 'RANDOM_RESIDUAL VALUES', 3), info = key)
  }
  ## more than 20 traits: a row continues on the next line, 20 fields to a
  ## line. BLUPF90+ 2.73 echo of matrix(-0.001, 25, 25) with 0.05 on the
  ## diagonal, the residual matrix of the parameter file of its fit.
  out <- readLines(file.path(testdata, 'issue265_echo_25traits.log'))
  echo <- echo_of(out)
  expect_identical(nchar(echo), rep(c(240L, 60L), 25))
  R <- matrix(-0.001, 25, 25); diag(R) <- 0.05
  expect_identical(parse_residual_echo(echo, 25), R)
})

test_that("an echo printed by other versions of the backend is read field by field (#265)", {
  ## AI-REMLF90 1.122 (10 traits) and REMLF90 (5 traits) print the same
  ## fields. Checked against the numbers a pattern finds in each line, which
  ## does not depend on blanks.
  num_re <- '-?[0-9]*\\.[0-9]+(E[-+][0-9]+)?'
  for (f in c('airemlf90_log_4.txt', 'remlf90_log_1.txt', 'issue214_echo_ai.log')) {
    out <- readLines(file.path(testdata, f))
    echo <- echo_of(out)
    n <- as.integer(sub('.*Traits +', '', grep('Number of Traits', out, value = TRUE)))
    by_pattern <- matrix(as.numeric(unlist(regmatches(echo, gregexpr(num_re, echo)))),
                         n, n, byrow = TRUE)
    m <- parse_residual_echo(echo, n)
    expect_identical(m, by_pattern, info = f)
    expect_true(isSymmetric(m), info = f)
  }
  ## AI-REMLF90 counts the 55 (co)variances of its ten traits, all started
  ## away from 0
  out <- readLines(file.path(testdata, 'airemlf90_log_4.txt'))
  expect_identical(sum(parse_residual_echo(echo_of(out), 10)[lower.tri(diag(10), TRUE)] != 0),
                   as.integer(sub('.*=', '', grep('# free parameters=', out, value = TRUE))))
})

test_that("an echo that splits on blanks is read as before (#265)", {
  ## every captured output whose echo splits on blanks: the same matrix
  logs <- c('airemlf90_log_1.txt', 'airemlf90_log_2.txt', 'airemlf90_log_3.txt',
            'issue214_unestimable_ai.log', 'issue51_analytic_ai.log',
            'issue40_capped_ai.log', 'issue40_capped_em_mt.log',
            'issue211_bound_mt_ai.log', 'issue211_bound_comp_ai.log')
  for (f in logs) {
    out <- readLines(file.path(testdata, f))
    echo <- echo_of(out)
    old <- parse.txtmat(echo)
    expect_identical(parse_residual_echo(echo, nrow(old)), old, info = f)
  }
})

test_that("a three-digit exponent, printed without its E, is read (#265)", {
  ## BLUPF90+ 2.73 echo of a start of 1e100 and -1e49
  expect_identical(parse_residual_echo(c(' 0.10000+101-0.10000E+50',
                                         '-0.10000E+50  1.0000    '), 2),
                   matrix(c(1e100, -1e49, -1e49, 1), 2))
})

test_that("an echo that cannot be read at all still falls back to the estimates without traits= (#214, #265)", {
  ## issue214_echo_ai.log (see index.json) with its echo removed: the 12 names
  ## come from the estimates, all of them away from 0
  set.seed(5)
  fam <- factor(sample(20, 300, replace = TRUE))
  u <- matrix(rnorm(60), 20)
  data <- data.frame(fam = fam, y1 = u[as.integer(fam), 1] + rnorm(300),
                     y2 = u[as.integer(fam), 2] + rnorm(300),
                     y3 = u[as.integer(fam), 3] + rnorm(300))
  G0 <- matrix(.3, 3, 3); diag(G0) <- 1
  mc <- call('remlf90', fixed = quote(cbind(y1, y2, y3) ~ 1),
             random = ~ fam, data = quote(data))
  mf <- build.mf(mc)
  effects <- build.effects(mf, NULL, NULL, NULL, list(fam = G0))
  out <- readLines(file.path(testdata, 'issue214_echo_ai.log'))
  at <- grep('Residual (co)variance Matrix', out, fixed = TRUE)
  out <- out[-(at + 1:3)]
  expect_warning(res <- parse_results(file.path(testdata, 'issue214_echo_ai.sol'),
                                      effects, mf, out, 'ai', quote(remlf90())), NA)
  expect_identical(nrow(res$reml$invAI), 12L)
  expect_identical(rownames(res$reml$invAI)[7:12],
                   c('resid.y1', 'resid.y1_resid.y2', 'resid.y1_resid.y3',
                     'resid.y2', 'resid.y2_resid.y3', 'resid.y3'))
})
