### logLik(), nobs(), AIC() and BIC() of real fits (#199, #202, #203) ###
context("logLik(), nobs(), AIC() and BIC() of real fits (#199, #202, #203)")

## Two traits, 4 blocks of site s3 of douglas: 174 records. H04 is observed
## in all of them, C13 in 169 (rows 70, 81, 99, 128 and 143 are missing). All
## 9 levels of orig are observed in both traits.
dg <- droplevels(subset(douglas, site == "s3"))
dg <- droplevels(subset(dg, block %in% levels(dg$block)[1:4]))

fit_dg <- function(data, ...)
  suppressMessages(remlf90(cbind(H04, C13) ~ orig, random = ~ block,
                           data = data, ...))

test_that("a two-trait fit counts each covariance once, as the backend's AIC (#199)", {
  expect_identical(nrow(dg), 174L)
  expect_identical(which(is.na(dg$C13)), c(70L, 81L, 99L, 128L, 143L))
  expect_false(anyNA(dg$H04))
  expect_identical(nlevels(dg$orig), 9L)
  expect_identical(nlevels(droplevels(dg$orig[!is.na(dg$C13)])), 9L)

  for (method in c('ai', 'em')) {
    fit <- fit_dg(dg, method = method)
    m2logL <- fit$fit[['-2logL']]
    ## block and residual: 2 x 2 matrices, 3 parameters each
    expect_identical(attr(logLik(fit), 'df'), 6)
    ## the backend's own AIC, from its output
    expect_equal(fit$fit$AIC - m2logL, 2 * 6)
    expect_equal(AIC(fit), fit$fit$AIC)
    expect_equal(AIC(fit), extractAIC(fit))
    expect_equal(summary(fit)$model.fit$AIC, fit$fit$AIC)
    ## 174 + 169 = 343 values; 9 levels of orig in each trait
    expect_identical(nobs(fit), 343L)
    expect_identical(attributes(logLik(fit))[c('nall', 'nobs')],
                     list(nall = 343L, nobs = 343L - 18L))
    expect_equal(BIC(fit), m2logL + log(325) * 6)
    expect_equal(summary(fit)$model.fit$BIC, BIC(fit))
    expect_error(logLik(fit, REML = FALSE), 'maximum likelihood')
  }
})

test_that("a covariance held at zero by its initial value is not counted (#199, #8)", {
  fit <- fit_dg(dg, var.ini = list(block = diag(c(100, 1)),
                                   residuals = matrix(c(1000, 10, 10, 2), 2)))
  ## two block variances and the residual matrix: 5
  expect_identical(attr(logLik(fit), 'df'), 5)
  expect_equal(fit$fit$AIC - fit$fit[['-2logL']], 2 * 5)
  expect_equal(AIC(fit), fit$fit$AIC)
})

test_that("the counts and the likelihood do not depend on the order of the records", {
  fit <- fit_dg(dg)
  set.seed(3)
  o <- sample(nrow(dg))
  rev <- fit_dg(dg[o, ])
  expect_equal(as.numeric(logLik(rev)), as.numeric(logLik(fit)),
               tolerance = 1e-8)
  expect_identical(attributes(logLik(rev)), attributes(logLik(fit)))
  expect_identical(nobs(rev), nobs(fit))
  expect_equal(AIC(rev), AIC(fit), tolerance = 1e-8)
  expect_equal(BIC(rev), BIC(fit), tolerance = 1e-8)
})


## One trait, 3 blocks of globulus: 208 records, 14 levels of gg. Level 6
## has two records: one gets a missing response and the other a weight of
## zero, so gg has 13 levels with a value left.
d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))
i6 <- which(d$gg == '6')
d$phe_X[c(1:3, i6[1])] <- NA
w <- rep(1, nrow(d))
w[c(i6[2], 10)] <- 0

fit_gl <- function(data, weights, ...)
  suppressMessages(suppressWarnings(
    remlf90(phe_X ~ gg, random = ~ bl, data = data, weights = weights, ...)))

test_that("nobs() leaves out missing responses and weights of zero (#202, #203)", {
  expect_identical(nrow(d), 208L)
  expect_identical(nlevels(d$gg), 14L)
  expect_identical(length(i6), 2L)
  expect_false(any(c(i6, 10L) %in% 1:3))
  expect_false(10L %in% i6)
  expect_identical(sum(is.na(d$phe_X) | w == 0), 6L)
  expect_identical(length(unique(d$gg[!is.na(d$phe_X) & w != 0])), 13L)

  fit <- fit_gl(d, w)
  expect_identical(fit$weights, w)
  expect_identical(weights(fit), w)
  ## 208 - 4 missing - 2 of weight zero
  expect_identical(nobs(fit), 202L)
  expect_identical(attributes(logLik(fit))[c('nall', 'nobs', 'df')],
                   list(nall = 202L, nobs = 202L - 13L, df = 2))
  expect_equal(AIC(fit), fit$fit$AIC)
  expect_equal(BIC(fit), fit$fit[['-2logL']] + log(189) * 2)
  expect_error(logLik(fit, REML = FALSE), 'maximum likelihood')

  ## and in another order
  set.seed(4)
  o <- sample(nrow(d))
  rev <- fit_gl(d[o, ], w[o])
  expect_identical(attributes(logLik(rev)), attributes(logLik(fit)))
  expect_equal(as.numeric(logLik(rev)), as.numeric(logLik(fit)),
               tolerance = 1e-8)
  expect_equal(BIC(rev), BIC(fit), tolerance = 1e-8)

  ## without weights only the missing responses are left out
  expect_identical(nobs(fit_gl(d, NULL)), 204L)
})

test_that("the competition model counts the genetic covariance once (#199)", {
  ## direct and competition genetic variances and their covariance, pec and
  ## the residual: 5. Two rounds are enough for the count.
  dc <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))
  expect_warning(
    fit <- suppressMessages(
      remlf90(phe_X ~ gg,
              genetic = list(model = 'competition',
                             pedigree = globulus[, 1:3], id = 'self',
                             coord = dc[, c('x', 'y')],
                             competition_decay = 1,
                             pec = list(present = TRUE)),
              data = dc, progsf90.options = 'maxrounds 2')),
    'did not converge')
  expect_identical(attr(logLik(fit), 'df'), 5)
  expect_equal(fit$fit$AIC - fit$fit[['-2logL']], 2 * 5)
  expect_equal(AIC(fit), fit$fit$AIC)
})


## The rank of the fixed effects from the backend's factorisation, against a
## count by hand, on several kinds of model. Three blocks of globulus: 208
## records, all observed; gg has 14 levels, and gg2 is a copy of it.
g3 <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))
g3$gg2 <- g3$gg
fitq <- function(...) suppressWarnings(suppressMessages(remlf90(...)))
fspak_line <- function(fit, pattern) {
  out <- fit$reml$output
  first_number(sub('.*=', '', tail(grep(pattern, out, value = TRUE), 1)))
}
rank_of <- function(fit) attr(logLik(fit), 'nall') - attr(logLik(fit), 'nobs')

test_that("the rank of the fixed effects is the backend's on the usual models (#203)", {
  expect_identical(nlevels(g3$gg), 14L)
  expect_false(anyNA(g3$phe_X))
  ped <- globulus[, 1:3]
  fits <- list(
    random = fitq(phe_X ~ gg + gg2, random = ~ bl, data = g3),
    em = fitq(phe_X ~ gg + gg2, random = ~ bl, data = g3, method = 'em'),
    animal = fitq(phe_X ~ gg, data = g3,
                  genetic = list(model = 'add_animal', pedigree = ped,
                                 id = 'self')),
    AR = fitq(phe_X ~ gg, data = g3,
              spatial = list(model = 'AR', coord = g3[, c('x', 'y')],
                             rho = c(.8, .8))),
    splines = fitq(phe_X ~ gg, data = g3, method = 'em',
                   spatial = list(model = 'splines',
                                  coord = g3[, c('x', 'y')],
                                  n.knots = c(3, 3))),
    blocks = fitq(phe_X ~ gg, data = g3,
                  spatial = list(model = 'blocks', coord = g3[, c('x', 'y')],
                                 id = 'bl')))
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    ## the backend's own count: rank of the equations less the random ones
    nfixed <- if (nm %in% c('random', 'em')) 28 else 14
    random <- fspak_line(fit, 'DIMENSION OF MATRIX *=') - nfixed
    expect_identical(fspak_line(fit, '^ *RANK *=') - random, 14, info = nm)
    expect_identical(rank_of(fit), 14L, info = nm)
  }
  ## two traits with missing values in one: 9 levels of orig in each
  expect_identical(rank_of(fit_dg(dg)), 18L)
})

test_that("the rank is computed in R where the backend's count does not hold (#203)", {
  inc <- model.matrix(~ 0 + bl, g3)
  ## a singular precision (a first-order random walk on the three blocks):
  ## the backend finds one random equation singular too, 16 of 17
  Q <- matrix(c(1, -1, 0, -1, 2, -1, 0, -1, 1), 3)
  fit <- fitq(phe_X ~ gg, generic = list(bl = list(inc, precision = Q)),
              data = g3)
  expect_identical(fspak_line(fit, '^ *RANK *='), 16)
  expect_identical(rank_of(fit), 14L)

  ## an effect excluded from a trait: its equations of that trait are empty
  a <- c(-3, -2, -1, 1, 2, 3)
  d51 <- data.frame(rep = factor(rep(seq_along(a), each = 4)),
                    y1 = 10 + rep(a, each = 4) + rep(c(-1, 1, -1, 1), 6),
                    y2 = 20 + rep(c(-2, -2, 2, 2), 6))
  fit <- fitq(cbind(y1, y2) ~ 1, random = ~ rep, data = d51,
              traits = list(rep = 'y1'),
              var.ini = list(rep = diag(c(5, 0)), residuals = diag(c(1, 4))))
  expect_identical(fspak_line(fit, '^ *RANK *='), 8)
  expect_identical(rank_of(fit), 2L)

  ## OPTION use_yams prints no statistics of FSPAK
  fit <- fitq(phe_X ~ gg + gg2, random = ~ bl, data = g3,
              progsf90.options = 'use_yams')
  expect_false(any(grepl('DIMENSION OF MATRIX', fit$reml$output)))
  expect_identical(rank_of(fit), 14L)
})
