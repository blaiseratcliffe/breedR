### A residual covariance of traits that no record observes together (#214) ###
context("Residual covariance of traits that no record observes together (#214)")

## Three sites as traits, each record observed at one site only: 100 records
## a site, 20 families. The data of the fixture
## inst/testdata/issue214_unestimable_ai.{log,sol} (see index.json).
issue214_data <- function() {
  set.seed(214)
  fam <- factor(sample(20, 300, replace = TRUE))
  site <- rep(1:3, each = 100)
  u <- matrix(rnorm(60), 20) %*% chol(matrix(.6, 3, 3) + diag(.4, 3))
  y <- 10 * site + u[cbind(as.integer(fam), site)] + rnorm(300, sd = 1.5)
  dat <- data.frame(fam = fam)
  for (s in 1:3) dat[[paste0('y', s)]] <- ifelse(site == s, y, NA)
  dat
}

G0 <- matrix(.3, 3, 3); diag(G0) <- 1
R0 <- matrix(.5, 3, 3); diag(R0) <- 2

## The start of the warning, which names the pairs
unestimable_re <- 'No record observes both traits of'

## Runs the expression, and returns its warnings' messages, muffled
collect_warnings <- function(expr) {
  warns <- character()
  withCallingHandlers(
    expr,
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart('muffleWarning')
    })
  warns
}

## remlf90() up to the parameter file, which the package's own writer puts in a
## directory of the test: no binaries involved. Returns the warnings and the
## lines of the file.
write_parameters <- function(...) {
  pardir <- tempfile('issue214-')
  dir.create(pardir)
  on.exit(unlink(pardir, recursive = TRUE))
  real_write <- write.progsf90
  local_mocked_bindings(
    check_progsf90 = function(...) TRUE,
    write.progsf90 = function(pf90, dir) {
      real_write(pf90, pardir)
      stop('parameter file reached')
    },
    .package = 'breedR')
  warns <- collect_warnings(
    expect_error(suppressMessages(remlf90(...)), 'parameter file reached'))
  list(warnings = warns,
       parameters = readLines(file.path(pardir, 'parameters')))
}

## The rows of the residual matrix in a parameter file
residual_lines <- function(par, n) par[which(par == 'RANDOM_RESIDUAL VALUES') + seq_len(n)]

test_that("a non-zero initial residual covariance of traits never observed together is kept, with a warning naming the pairs", {
  dat <- issue214_data()
  expect_identical(unname(crossprod(!is.na(as.matrix(dat[, c('y1', 'y2', 'y3')])))),
                   diag(100, 3))

  ## every pair
  out <- write_parameters(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = dat,
                          var.ini = list(fam = G0, residuals = R0))
  expect_length(out$warnings, 1L)
  expect_identical(
    out$warnings,
    paste('No record observes both traits of y1 and y2, y1 and y3, y2 and y3,',
          'so their residual covariance cannot be estimated: the backend',
          'holds it at 0. Its initial value is not 0, so it is counted as a',
          'parameter in the AIC and in the df of logLik(). An initial value',
          'of 0 leaves it out.'))
  ## written as given
  expect_identical(residual_lines(out$parameters, 3),
                   c('2 0.5 0.5', '0.5 2 0.5', '0.5 0.5 2'))

  ## one pair: only that pair is named
  R1 <- diag(2, 3); R1[1, 3] <- R1[3, 1] <- .25
  out <- write_parameters(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = dat,
                          var.ini = list(fam = G0, residuals = R1))
  expect_length(out$warnings, 1L)
  expect_match(out$warnings, 'both traits of y1 and y3, so', fixed = TRUE)
  expect_false(grepl('y2', out$warnings, fixed = TRUE))
  expect_identical(residual_lines(out$parameters, 3),
                   c('2 0 0.25', '0 2 0', '0.25 0 2'))

  ## with traits = for the random term: the residual is not restricted
  out <- write_parameters(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = dat,
                          traits = list(fam = c('y1', 'y2')),
                          var.ini = list(fam = G0, residuals = R0))
  expect_length(out$warnings, 1L)
  expect_match(out$warnings, 'y1 and y2, y1 and y3, y2 and y3, so', fixed = TRUE)
  expect_identical(residual_lines(out$parameters, 3),
                   c('2 0.5 0.5', '0.5 2 0.5', '0.5 0.5 2'))
})

test_that("only the pairs that no record observes together are named (#214)", {
  ## y1 and y2 observed together on the records of site 1; y3 alone
  dat <- issue214_data()
  dat$y2[1:100] <- dat$y1[1:100] + 1
  out <- write_parameters(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = dat,
                          var.ini = list(fam = G0, residuals = R0))
  expect_length(out$warnings, 1L)
  expect_match(out$warnings, 'both traits of y1 and y3, y2 and y3, so', fixed = TRUE)
})

test_that("a custom default.initial.variance is checked as a given matrix is (#214)", {
  ## The package's default zeroes these covariances (#71); a custom default
  ## function is used as it is, and its matrix is the one the backend reads
  old <- breedR.getOption('default.initial.variance')
  on.exit(breedR.setOption('default.initial.variance', old))
  breedR.setOption('default.initial.variance',
                   quote(function(...) matrix(c(2, .5, .5, .5, 2, .5, .5, .5, 2), 3)))
  out <- write_parameters(cbind(y1, y2, y3) ~ 1, random = ~ fam,
                          data = issue214_data())
  expect_length(grep(unestimable_re, out$warnings, fixed = TRUE), 1L)
  expect_match(grep(unestimable_re, out$warnings, fixed = TRUE, value = TRUE),
               'y1 and y2, y1 and y3, y2 and y3, so', fixed = TRUE)
  expect_identical(residual_lines(out$parameters, 3),
                   c('2 0.5 0.5', '0.5 2 0.5', '0.5 0.5 2'))
})

test_that("fits without such a pair give no warning and the same parameter file (#214)", {
  dat <- issue214_data()
  ## residual covariances at 0
  out <- write_parameters(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = dat,
                          var.ini = list(fam = G0, residuals = diag(2, 3)))
  expect_identical(out$warnings, character())
  expect_identical(residual_lines(out$parameters, 3),
                   c('2 0 0', '0 2 0', '0 0 2'))
  ## the default start: its covariances of these pairs are 0 (#71)
  out <- write_parameters(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = dat)
  expect_identical(out$warnings, character())
  ## every pair observed together: a covariance that is estimated
  full <- data.frame(fam = dat$fam, y1 = rowSums(dat[, 2:4], na.rm = TRUE))
  full$y2 <- full$y1 + rep(c(-1, 1), 150)
  full$y3 <- full$y1 + rep(c(1, 0, -1), 100)
  out <- write_parameters(cbind(y1, y2, y3) ~ 1, random = ~ fam, data = full,
                          var.ini = list(fam = G0, residuals = R0))
  expect_identical(out$warnings, character())
  expect_identical(residual_lines(out$parameters, 3),
                   c('2 0.5 0.5', '0.5 2 0.5', '0.5 0.5 2'))
  ## one trait
  out <- write_parameters(y1 ~ 1, random = ~ fam, data = full,
                          var.ini = list(fam = 1, residuals = 2))
  expect_identical(out$warnings, character())
  ## heterogeneous residual variances: the backend does not count the residual
  ## covariances (BLUPF90+ 2.73: 12 free parameters with R0 and with diag)
  dat$x <- seq(0, 1, length.out = 300)
  out <- write_parameters(cbind(y1, y2, y3) ~ x, random = ~ fam, data = dat,
                          var.ini = list(fam = G0, residuals = R0),
                          progsf90.options = hetres_options(
                            covariate_cols = c(5, 5, 5),
                            initial = c(.5, .5, .5, .1, .1, .1)))
  expect_identical(out$warnings, character())
})

test_that("an AR rho grid warns once, not once per rho (#214)", {
  ## Every rho is fitted by a call of remlf90() with the grid's residual
  ## matrix. The outer call warns; the fits of the rhos do not. Stop each
  ## per-rho fit once its arguments are checked, as test-AR.R does: no
  ## binaries, and no cluster is started.
  n_fits <- 0L
  local_mocked_bindings(
    check_progsf90 = function(...) TRUE,
    build.effects = function(...) {
      n_fits <<- n_fits + 1L
      stop('per-rho fit reached')
    },
    .package = 'breedR')
  dat <- issue214_data()
  sp <- list(model = 'AR', coordinates = expand.grid(x = 1:20, y = 1:15),
             rho = rbind(c(.2, .5), c(.7, .3), c(.5, .5)), var.ini = G0)
  fit_grid <- function(...)
    suppressMessages(remlf90(cbind(y1, y2, y3) ~ 1, random = ~ fam,
                             spatial = sp, data = dat,
                             var.ini = list(fam = G0, residuals = R0), ...))

  ## sequential: the outer call, then a fit for each of the 3 rhos
  warns <- collect_warnings(
    expect_error(fit_grid(), 'All rho combinations failed'))
  expect_identical(n_fits, 3L)
  expect_length(grep(unestimable_re, warns, fixed = TRUE), 1L)
  expect_match(grep(unestimable_re, warns, fixed = TRUE, value = TRUE),
               'y1 and y2, y1 and y3, y2 and y3, so', fixed = TRUE)

  ## parallel: the outer call, then the fit of the seed rho, which stops at
  ## the seed-directory guard, before makeCluster()
  n_fits <- 0L
  warns <- collect_warnings(
    expect_error(fit_grid(parallel = 2), 'produced no fit directory'))
  expect_identical(n_fits, 1L)
  expect_length(grep(unestimable_re, warns, fixed = TRUE), 1L)
})

test_that("the inverse AI matrix of such a fit is named, with a row for each counted covariance (#214)", {
  ## BLUPF90+ 2.73 fit of issue214_data() from G0 and R0: 12 free parameters,
  ## and 12 rows of the inverse AI matrix, the three residual covariances
  ## among them, at 0
  data <- issue214_data()
  mc <- call('remlf90', fixed = quote(cbind(y1, y2, y3) ~ 1),
             random = ~ fam, data = quote(data))
  mf <- build.mf(mc)
  effects <- build.effects(mf, NULL, NULL, NULL, list(fam = G0))
  out <- readLines(file.path(testdata, 'issue214_unestimable_ai.log'))
  expect_match(grep('free parameters=', out, value = TRUE), ' 12$')
  res <- parse_results(file.path(testdata, 'issue214_unestimable_ai.sol'),
                       effects, mf, out, 'ai', quote(remlf90()))
  cov_names <- c('resid.y1_resid.y2', 'resid.y1_resid.y3', 'resid.y2_resid.y3')
  expect_identical(rownames(res$reml$invAI),
                   c('fam.y1', 'fam.y1_fam.y2', 'fam.y1_fam.y3', 'fam.y2',
                     'fam.y2_fam.y3', 'fam.y3', 'resid.y1', cov_names[1:2],
                     'resid.y2', cov_names[3], 'resid.y3'))
  expect_identical(colnames(res$reml$invAI), rownames(res$reml$invAI))
  ## the rows of the covariances held at 0 are those of zeros
  expect_true(all(res$reml$invAI[cov_names, ] == 0))
  ## each variance by its name: its S.E. is the one the backend prints
  se <- sqrt(diag(res$reml$invAI))
  expect_equal(unname(se[c('resid.y1', 'resid.y2', 'resid.y3')]),
               unname(diag(res$var[['Residual', 'S.E.']])), tolerance = 1e-4)
  expect_equal(unname(se[c('fam.y1', 'fam.y2', 'fam.y3')]),
               unname(diag(res$var[['fam', 'S.E.']])), tolerance = 1e-4)
  ## and the estimates are those of the backend, covariances at exactly 0
  R <- res$var[['Residual', 'Estimated variances']]
  expect_true(all(R[row(R) != col(R)] == 0))
})

## Every trait observed in every record: the data of the fixture
## inst/testdata/issue214_echo_ai.{log,sol} (see index.json)
issue214_echo_data <- function() {
  set.seed(5)
  fam <- factor(sample(20, 300, replace = TRUE))
  u <- matrix(rnorm(60), 20)
  data.frame(fam = fam, y1 = u[as.integer(fam), 1] + rnorm(300),
             y2 = u[as.integer(fam), 2] + rnorm(300),
             y3 = u[as.integer(fam), 3] + rnorm(300))
}

test_that("an echo of the initial residual that does not split on blanks is read, and names all 12 rows (#214, #265)", {
  ## BLUPF90+ 2.73 fit of issue214_echo_data() from G0 and a residual start
  ## with 0.05 and -0.05 off the diagonal. The backend echoes it as
  ## '0.50000E-01-0.50000E-01', which parse.txtmat() cannot split; it is read
  ## by its fields (#265). Every estimate is non-zero, so the estimates, the
  ## fallback where the echo cannot be read, would give the same 12 names.
  data <- issue214_echo_data()
  mc <- call('remlf90', fixed = quote(cbind(y1, y2, y3) ~ 1),
             random = ~ fam, data = quote(data))
  mf <- build.mf(mc)
  effects <- build.effects(mf, NULL, NULL, NULL, list(fam = G0))
  out <- readLines(file.path(testdata, 'issue214_echo_ai.log'))
  at <- grep('Residual (co)variance Matrix', out, fixed = TRUE)
  expect_identical(out[at + 3L], '-0.50000E-01-0.50000E-01  2.0000    ')
  ## splitting on blanks cannot read it: parse_results() reads it by its
  ## fields (test-initial-residual-echo.R)
  expect_error(suppressWarnings(parse.txtmat(extract_block(at + 1L, out))))
  res <- NULL
  expect_warning(
    res <- parse_results(file.path(testdata, 'issue214_echo_ai.sol'),
                         effects, mf, out, 'ai', quote(remlf90())),
    NA)
  expect_identical(rownames(res$reml$invAI),
                   c('fam.y1', 'fam.y1_fam.y2', 'fam.y1_fam.y3', 'fam.y2',
                     'fam.y2_fam.y3', 'fam.y3', 'resid.y1',
                     'resid.y1_resid.y2', 'resid.y1_resid.y3', 'resid.y2',
                     'resid.y2_resid.y3', 'resid.y3'))
  expect_identical(colnames(res$reml$invAI), rownames(res$reml$invAI))
  ## each variance by its name: its S.E. is the one the backend prints
  se <- sqrt(diag(res$reml$invAI))
  expect_equal(unname(se[c('resid.y1', 'resid.y2', 'resid.y3')]),
               unname(diag(res$var[['Residual', 'S.E.']])), tolerance = 1e-4)
  expect_equal(unname(se[c('fam.y1', 'fam.y2', 'fam.y3')]),
               unname(diag(res$var[['fam', 'S.E.']])), tolerance = 1e-4)
})
