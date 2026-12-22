### The backend's sample behind the S.E. of a function of variances (#210)
##
## summary() and ?remlf90 describe how BLUPF90+ draws the variance components,
## and what it does where a function is undefined or infinite. This checks the
## description against the sample the backend writes on request.
context("Draws behind the S.E. of a function of variances (#210)")

## A small trial (globulus group 4, 52 trees) with poorly determined variances:
## the genetic variance has an S.E. larger than itself.
fit_functions <- function(functions) {
  suppressMessages(
    remlf90(fixed = phe_X ~ 1,
            genetic = list(model = 'add_animal',
                           pedigree = globulus[, 1:3],
                           id = 'self'),
            progsf90.options = c('out_se_covar_function',
                                 paste('se_covar_function', names(functions),
                                       functions)),
            data = subset(globulus, gg == 4)))
}

## One row per draw, in fields of 12 characters that may touch: the functions
## in the order of the options, then the variance components. Read here by
## position, not with the package's own parser.
read_draws <- function(fit, columns) {
  lines <- readLines(file.path(fit$reml$dir, 'samples_covfuncs'))
  draws <- lapply(seq_along(columns), function(i)
    as.numeric(substr(lines, 12 * i - 11, 12 * i)))
  as.data.frame(stats::setNames(draws, columns))
}

summary_text <- function(fit)
  paste(trimws(capture.output(print(summary(fit)))), collapse = ' ')

## 5 + sqrt(variance) is never 0, and is undefined for a negative variance
fit <- fit_functions(c(five = '5+G_2_2_1_1**0.5'))
smp <- read_draws(fit, c('five', 'h2', 'genetic', 'Residual'))


test_that("the columns of the sample are what they are taken to be", {
  expect_identical(colnames(fit$funvars), c('five', 'Heritability'))
  expect_lt(max(abs(smp$h2 - smp$genetic / (smp$genetic + smp$Residual))), 1e-4)
})

test_that("the draws are normal around the estimates, with the inverse AI matrix", {
  n <- nrow(smp)
  draws <- as.matrix(smp[, c('genetic', 'Residual')])
  V <- unname(fit$reml$invAI)
  ## five Monte Carlo standard errors
  expect_true(all(abs(colMeans(draws) - fit$var[, 1]) < 5 * sqrt(diag(V) / n)))
  expect_equal(unname(cov(draws)), V, tolerance = 0.07)
  expect_equal(unname(colMeans(draws < 0)),
               unname(pnorm(0, fit$var[, 1], sqrt(diag(V)))), tolerance = 0.1)
})

test_that("no draw is held at a boundary", {
  expect_gt(sum(smp$genetic < 0), 1000)
  expect_gt(sum(smp$Residual < 0), 1000)
  expect_gt(sum(smp$h2 < 0), 1000)
  expect_gt(sum(smp$h2 > 1), 1000)
  expect_identical(sum(smp$h2 == 0 | smp$h2 == 1), 0L)
})

test_that("a draw at which the function is undefined counts as 0", {
  expect_identical(smp$five == 0, smp$genetic < 0)
})

test_that("the Sample Mean and the S.E. are those of all the draws", {
  for (f in list(c('five', 'five'), c('h2', 'Heritability'))) {
    x <- smp[[f[1]]]
    expect_equal(c(mean(x), sd(x)),
                 unname(fit$funvars[c('sample mean', 'sample sd'), f[2]]),
                 tolerance = 1e-4)
  }
})

test_that("summary() describes this sample", {
  out <- summary_text(fit)
  expect_match(out, 'Note: for five, Heritability the Sample Mean departs')
  expect_match(out, 'A variance can be drawn negative', fixed = TRUE)
  expect_match(out, 'undefined counts as 0', fixed = TRUE)
  expect_false(grepl('pulled back', out))
})

test_that("infinite draws, not undefined ones, make the Sample Mean and S.E. non-finite", {
  ## 0/0 at the estimate and at every draw; and 1/0 at the draws with a negative
  ## variance only, finite at the others and at the estimate
  expect_warning(
    fit <- fit_functions(
      c(undefined = '3+(R_1_1-R_1_1)/(G_2_2_1_1-G_2_2_1_1)',
        infinite = '1/(G_2_2_1_1+abs(G_2_2_1_1))')),
    'non-finite value .* undefined, infinite')
  smp <- read_draws(fit, c('undefined', 'infinite', 'h2', 'genetic', 'Residual'))
  sampled <- fit$funvars[c('sample mean', 'sample sd'), ]

  expect_true(is.nan(fit$funvars['mean', 'undefined']))
  expect_true(all(smp$undefined == 0))
  expect_identical(unname(sampled[, 'undefined']), c(0, 0))

  expect_true(is.finite(fit$funvars['mean', 'infinite']))
  expect_gt(sum(smp$genetic < 0), 1000)
  expect_identical(smp$infinite == Inf, smp$genetic < 0)
  expect_false(any(is.finite(sampled[, 'infinite'])))

  out <- summary_text(fit)
  expect_match(out, 'Note: for undefined, infinite the backend reported')
  expect_match(out, 'not finite means the function was infinite at some draws',
               fixed = TRUE)
})

test_that("a function undefined at the REML solution has an Estimate of NaN", {
  ## the genetic variance is positive at the solution, and negative at some draws
  expect_warning(
    fit <- fit_functions(c(root = 'sqrt(-1*G_2_2_1_1)')), 'non-finite value .* root')
  smp <- read_draws(fit, c('root', 'h2', 'genetic', 'Residual'))

  ## in the backend's own output, and as read
  at <- grep('^root ', trimws(fit$reml$output))
  expect_match(fit$reml$output[at + 1], '^ *Mean: +NaN *$')
  expect_true(is.nan(fit$funvars['mean', 'root']))

  ## the undefined draws are 0, and leave the Sample Mean and S.E. finite
  expect_identical(smp$root == 0, smp$genetic > 0)
  expect_true(all(is.finite(fit$funvars[c('sample mean', 'sample sd'), 'root'])))

  out <- summary_text(fit)
  expect_match(out, 'an Estimate of NaN means it is undefined there', fixed = TRUE)
  expect_match(out, 'Note: for root the backend reported')
})
