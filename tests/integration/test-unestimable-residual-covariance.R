### Fits with a residual covariance of traits never observed together (#214) ###
context("Fits with a residual covariance of traits never observed together (#214)")

## Three sites as traits, each record observed at one site only: 100 records
## a site, 20 families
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

fit_214 <- function(residuals, ...)
  suppressMessages(remlf90(cbind(y1, y2, y3) ~ 1, random = ~ fam,
                           data = issue214_data(),
                           var.ini = list(fam = G0, residuals = residuals), ...))

## The backend's own count and AIC, from its output
free_parameters <- function(fit)
  as.numeric(sub('.*=', '', grep('# free parameters=', fit$reml$output,
                                 value = TRUE)))
backend_aic <- function(fit)
  as.numeric(sub('^.*AIC = *([^ ]+) .*$', '\\1',
                 tail(grep('AIC =', fit$reml$output, value = TRUE), 1)))

## The names of the inverse AI matrix, by hand: the family matrix, then the
## residual one, lower triangle by columns
fam_names <- c('fam.y1', 'fam.y1_fam.y2', 'fam.y1_fam.y3', 'fam.y2',
               'fam.y2_fam.y3', 'fam.y3')
cov_names <- c('resid.y1_resid.y2', 'resid.y1_resid.y3', 'resid.y2_resid.y3')

test_that("a non-zero initial residual covariance of traits never observed together is counted, held at 0, and named (#214)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")

  fit0 <- NULL
  expect_warning(fit0 <- fit_214(diag(2, 3)), NA)
  expect_warning(fit1 <- fit_214(R0),
                 'y1 and y2, y1 and y3, y2 and y3, .*cannot be estimated')

  ## The value is the one given
  par <- readLines(file.path(fit1$reml$dir, 'parameters'))
  expect_identical(par[which(par == 'RANDOM_RESIDUAL VALUES') + 1:3],
                   c('2 0.5 0.5', '0.5 2 0.5', '0.5 0.5 2'))

  ## The backend holds the covariances at 0, and the fit is that of the start
  ## at 0
  R1 <- fit1$var[['Residual', 'Estimated variances']]
  expect_true(all(R1[row(R1) != col(R1)] == 0))
  expect_equal(fit1$var, fit0$var, tolerance = 1e-4)
  expect_equal(fit1$fit[['-2logL']], fit0$fit[['-2logL']], tolerance = 1e-8)

  ## Counted as documented: 6 family (co)variances and 3 residual variances,
  ## and the 3 residual covariances started at 0.5
  expect_identical(free_parameters(fit0), 9)
  expect_identical(free_parameters(fit1), 12)
  expect_identical(attr(logLik(fit0), 'df'), 9)
  expect_identical(attr(logLik(fit1), 'df'), 12)
  expect_equal(backend_aic(fit1), fit1$fit[['-2logL']] + 2 * 12, tolerance = 1e-10)
  expect_equal(AIC(fit1), backend_aic(fit1), tolerance = 1e-10)
  expect_equal(extractAIC(fit1), backend_aic(fit1), tolerance = 1e-10)
  expect_equal(AIC(fit1) - AIC(fit0), 2 * 3, tolerance = 1e-6)

  ## The inverse AI matrix keeps its names: a row for each counted parameter
  expect_identical(rownames(fit0$reml$invAI),
                   c(fam_names, 'resid.y1', 'resid.y2', 'resid.y3'))
  expect_identical(rownames(fit1$reml$invAI),
                   c(fam_names, 'resid.y1', cov_names[1:2], 'resid.y2',
                     cov_names[3], 'resid.y3'))
  expect_true(all(fit1$reml$invAI[cov_names, ] == 0))
  keep <- rownames(fit0$reml$invAI)
  expect_equal(fit1$reml$invAI[keep, keep], fit0$reml$invAI, tolerance = 1e-3)
  expect_equal(unname(sqrt(diag(fit1$reml$invAI))[c('resid.y1', 'resid.y2', 'resid.y3')]),
               unname(diag(fit1$var[['Residual', 'S.E.']])), tolerance = 1e-4)
})

test_that("one pair started away from 0 is the only one named and counted (#214)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  R1 <- diag(2, 3); R1[1, 2] <- R1[2, 1] <- .5
  expect_warning(fit <- fit_214(R1), 'both traits of y1 and y2, so')
  expect_identical(free_parameters(fit), 10)
  expect_identical(attr(logLik(fit), 'df'), 10)
  expect_equal(AIC(fit), backend_aic(fit), tolerance = 1e-10)
  expect_identical(rownames(fit$reml$invAI),
                   c(fam_names, 'resid.y1', cov_names[1], 'resid.y2',
                     'resid.y3'))
})

test_that("EM-REML counts the same, and warns the same (#214)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  expect_warning(fit <- fit_214(R0, method = 'em'), 'y1 and y2, y1 and y3, y2 and y3')
  expect_identical(free_parameters(fit), 12)
  expect_identical(attr(logLik(fit), 'df'), 12)
  expect_equal(AIC(fit), backend_aic(fit), tolerance = 1e-10)
  R <- fit$var$Residual
  expect_true(all(R[row(R) != col(R)] == 0))
})

test_that("an AR rho grid warns once, not once per rho, and holds the covariances at 0 (#214)", {
  skip_if_not(isTRUE(check_progsf90(quiet = TRUE)), "PROGSF90 binaries not installed")
  dat <- issue214_data()
  sp <- list(model = 'AR', coordinates = expand.grid(x = 1:20, y = 1:15),
             rho = rbind(c(.5, .5), c(.8, .8)), var.ini = G0)
  warns <- character()
  fit <- withCallingHandlers(
    suppressMessages(remlf90(cbind(y1, y2, y3) ~ 1, random = ~ fam,
                             spatial = sp, data = dat,
                             var.ini = list(fam = G0, residuals = R0))),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart('muffleWarning')
    })
  expect_length(grep('No record observes both traits of', warns, fixed = TRUE), 1L)
  expect_identical(nrow(fit$rho), 2L)
  expect_true(all(is.finite(fit$rho$loglik)))
  R <- fit$var[['Residual', 'Estimated variances']]
  expect_true(all(R[row(R) != col(R)] == 0))
})
