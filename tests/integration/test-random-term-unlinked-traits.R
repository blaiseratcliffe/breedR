### Fits with a random term whose levels do not link the traits (#213) ###
context("Fits with a random term whose levels do not link the traits (#213)")

## Three sites as traits, each record observed at one site only: 100 records
## a site, in 10 blocks of 10 records nested in the site. Block variances 4,
## 3 and 6, residual variances 10, 8 and 12.
issue213_data <- function() {
  set.seed(213)
  site <- rep(1:3, each = 100)
  block <- factor(paste0('s', site, ':', rep(1:10, each = 10, times = 3)))
  b <- rnorm(30, sd = rep(sqrt(c(4, 3, 6)), each = 10))
  e <- rnorm(300, sd = sqrt(c(10, 8, 12))[site])
  y <- c(20, 30, 40)[site] + b[as.integer(block)] + e
  dat <- data.frame(block = block, site = factor(site))
  for (s in 1:3) dat[[paste0('y', s)]] <- ifelse(site == s, y, NA)
  dat
}
dat <- issue213_data()
off <- function(m) row(m) != col(m)

## Half each site's variance, and the start main wrote by default for block:
## correlations of 0.1, two significant digits (?default_initial_variance)
s <- vapply(dat[c('y1', 'y2', 'y3')], stats::var, 0, na.rm = TRUE)/2
start_main <- 0.1 * sqrt(outer(s, s)); diag(start_main) <- s
start_main <- unname(signif(start_main, 2))

## The parameters, counted by hand from the design: the 3 variances of each
## matrix, a block covariance for each pair of sites that share a block, and a
## residual covariance for each pair that a record observes together.
shared <- crossprod(table(dat$block, dat$site) > 0)
together <- crossprod(!is.na(as.matrix(dat[c('y1', 'y2', 'y3')])))
n_par <- 3 + sum(shared[upper.tri(shared)] > 0) + 3 + sum(together[upper.tri(together)] > 0)

free_parameters <- function(fit)
  as.numeric(sub('.*=', '', grep('# free parameters=', fit$reml$output, value = TRUE)))

fit_213 <- function(...)
  suppressMessages(remlf90(cbind(y1, y2, y3) ~ 1, random = ~ block, data = dat, ...))

test_that("the default start holds the block covariances of the sites at 0, and the counts follow (#213)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  expect_identical(n_par, 6)
  expect_warning(fit <- fit_213(), NA)

  ## what the backend was given
  par <- readLines(file.path(fit$reml$dir, 'parameters'))
  at <- which(par == '(CO)VARIANCES')
  G0 <- do.call(rbind, lapply(strsplit(trimws(par[at + 1:3]), ' +'), as.numeric))
  expect_identical(G0[off(G0)], rep(0, 6))
  expect_equal(diag(G0), unname(signif(s, 2)))

  ## held at 0, with an S.E. of 0, as any covariance started at 0 (#8)
  G <- fit$var[['block', 'Estimated variances']]
  expect_true(all(G[off(G)] == 0))
  expect_true(all(fit$var[['block', 'S.E.']][off(G)] == 0))

  expect_identical(free_parameters(fit), n_par)
  expect_identical(attr(logLik(fit), 'df'), n_par)
  m2logL <- fit$fit[['-2logL']]
  expect_equal(AIC(fit), m2logL + 2 * n_par, tolerance = 1e-10)
  expect_equal(extractAIC(fit), AIC(fit), tolerance = 1e-10)
  ## 300 values, 3 intercepts
  expect_equal(BIC(fit), m2logL + log(300 - 3) * n_par, tolerance = 1e-10)
  expect_identical(rownames(fit$reml$invAI),
                   c('block.y1', 'block.y2', 'block.y3',
                     'resid.y1', 'resid.y2', 'resid.y3'))

  ## a block has a predicted effect of 0 in the sites it has no record of
  r <- ranef(fit)$block
  other <- outer(sub(':.*', '', rownames(r)), c('s1', 's2', 's3'), '!=')
  expect_identical(sum(other), 60L)
  expect_true(all(r[other] == 0))
})

test_that("main's default start, now given explicitly, warns, and gives the same identified estimates with 3 more parameters (#213)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  fit <- fit_213()
  expect_warning(
    main <- fit_213(var.ini = list(block = start_main,
                                   residuals = diag(diag(start_main)))),
    "'block' has records of both traits of y1 and y2, y1 and y3, y2 and y3, so",
    class = 'breedR_unestimable_covariance')
  ## the backend prints 5 significant digits
  for (j in 1:2)
    expect_equal(diag(main$var[['block', j]]), diag(fit$var[['block', j]]),
                 tolerance = 1e-4)
  expect_equal(main$var[['Residual', 1]], fit$var[['Residual', 1]], tolerance = 1e-4)
  expect_equal(diag(main$var[['Residual', 2]]), diag(fit$var[['Residual', 2]]),
               tolerance = 1e-4)
  expect_equal(main$fit[['-2logL']], fit$fit[['-2logL']], tolerance = 1e-8)
  ## the cells with records agree
  r <- ranef(fit)$block; rm <- ranef(main)$block
  own <- outer(sub(':.*', '', rownames(r)), c('s1', 's2', 's3'), '==')
  expect_equal(rm[own], r[own], tolerance = 1e-4)
  ## main counted the three covariances
  expect_identical(free_parameters(main), n_par + 3)
  expect_identical(attr(logLik(main), 'df'), n_par + 3)
  expect_equal(AIC(main) - AIC(fit), 6, tolerance = 1e-6)
})

test_that("one block term per site, the model meant, gives the same fit and count (#213)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  fit <- fit_213()
  d2 <- dat
  for (k in 1:3) d2[[paste0('bl', k)]] <- factor(ifelse(dat$site == k, as.character(dat$block), NA))
  sep <- suppressMessages(remlf90(cbind(y1, y2, y3) ~ 1, random = ~ bl1 + bl2 + bl3,
                                  data = d2, traits = list(bl1 = 'y1', bl2 = 'y2', bl3 = 'y3')))
  for (k in 1:3) for (j in 1:2)
    expect_equal(sep$var[[paste0('bl', k), j]][k, k], fit$var[['block', j]][k, k],
                 tolerance = 1e-4)
  expect_equal(sep$fit[['-2logL']], fit$fit[['-2logL']], tolerance = 1e-8)
  expect_identical(attr(logLik(sep), 'df'), n_par)
  expect_equal(AIC(sep), AIC(fit), tolerance = 1e-8)
})

test_that("EM-REML holds the covariances at 0 and counts the same (#213)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  fit <- fit_213()
  em <- fit_213(method = 'em')
  expect_true(all(em$var$block[off(em$var$block)] == 0))
  expect_identical(free_parameters(em), n_par)
  expect_identical(attr(logLik(em), 'df'), n_par)
  expect_equal(diag(em$var$block), diag(fit$var[['block', 1]]), tolerance = 1e-3)
})
