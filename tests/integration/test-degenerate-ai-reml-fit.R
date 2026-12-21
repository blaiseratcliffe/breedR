### Degenerate AI-REML fits, fitted (#211) ###
context("Degenerate AI-REML fits, fitted (#211)")

void_re  <- 'of exactly 0: this fit is void. Its variance components'
bound_msg <- function(component)
  paste0("The AI-REML run ended with the AI matrix bent in its last round, ",
         "while moving the variance of '", component, "' towards 0: read that ",
         "variance as 0, and its standard error and those of the functions of ",
         "it as meaningless.")

collect <- function(expr) {
  msgs <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    msgs <<- c(msgs, conditionMessage(w))
    invokeRestart('muffleWarning')
  })
  list(value = value, warnings = msgs)
}

fit_group <- function(group)
  suppressMessages(remlf90(fixed = phe_X ~ 1,
          genetic = list(model = 'add_animal', pedigree = globulus[, 1:3], id = 'self'),
          data = subset(globulus, gg == group)))

test_that("remlf90() warns once for each kind of degenerate fit, and returns the backend's values (#211)", {
  g1 <- collect(fit_group(1))
  expect_length(g1$warnings, 1L)
  expect_match(g1$warnings, void_re)
  expect_identical(unname(g1$value$var[, 1]), c(8.6883, 0))

  g12 <- collect(fit_group(12))
  expect_identical(g12$warnings, bound_msg('genetic'))
  expect_identical(unname(g12$value$var[, 1]), c(0.0075826, 13.904))
  expect_identical(g12$value$reml$rounds, 6277)

  ## an estimate near 0 that the backend reached: group 3 (REML 0.003544)
  g3 <- collect(fit_group(3))
  expect_length(g3$warnings, 0L)
  expect_identical(unname(g3$value$var[, 1]), c(0.0035311, 20.09))
})

test_that("an AR rho grid warns only for the fit it returns (#211)", {
  dat <- subset(globulus, x <= 42 & y <= 56)
  grid_fit <- function(rho)
    suppressMessages(remlf90(phe_X ~ 1, data = dat,
      spatial = list(model = 'AR', coordinates = dat[, c('x', 'y')], rho = rho)))
  ## rho (-0.8, -0.8) stops near a spatial variance of 0; (0.8, 0.8) wins
  ans <- collect(grid_fit(rbind(c(-.8, -.8), c(.8, .8))))
  expect_length(ans$warnings, 0L)
  expect_identical(unlist(ans$value$rho[which.max(ans$value$rho$loglik), 1:2], use.names = FALSE), c(.8, .8))
  ## both stop near it; (-0.2, -0.2) wins, and warns once
  ans <- collect(grid_fit(rbind(c(-.8, -.8), c(-.2, -.2))))
  expect_identical(ans$warnings, bound_msg('spatial'))
  expect_identical(unlist(ans$value$rho[which.max(ans$value$rho$loglik), 1:2], use.names = FALSE), c(-.2, -.2))
})

test_that("a fit whose last round is bent warns though it met the criterion (#211)", {
  ## AR rho (0.2, 0.2) on the window: convergence= 9.99e-13 after 1505 bent
  ## rounds, the residual on its way to 0 (independent REML: 0)
  dat <- subset(globulus, x <= 42 & y <= 56)
  ans <- collect(suppressMessages(remlf90(phe_X ~ 1, data = dat,
    spatial = list(model = 'AR', coordinates = dat[, c('x', 'y')], rho = c(.2, .2)))))
  expect_identical(ans$warnings, bound_msg('Residual'))
  expect_identical(unname(ans$value$var[, 1]), c(20.952, 0.032339))
  expect_identical(ans$value$reml$rounds, 1505)
})

test_that("a competition fit whose last round is bent warns, naming its single variance on the way to 0 (#211)", {
  ## The genetic component is a 2 x 2 matrix (direct, competition) for one
  ## trait, the residual a single variance: 376 rounds, all bent, convergence=
  ## 9.998e-13, the residual falling towards 0 (issue211_bound_comp_ai)
  dat <- droplevels(subset(globulus, bl %in% levels(globulus$bl)[1:2]))
  ans <- collect(suppressMessages(remlf90(phe_X ~ 1, data = dat,
    genetic = list(model = 'competition', pedigree = globulus[, 1:3], id = 'self',
                   coord = dat[, c('x', 'y')], competition_decay = 1),
    progsf90.options = 'maxrounds 400')))
  expect_identical(ans$warnings, bound_msg('Residual'))
  expect_equal(unname(ans$value$var[['genetic', 1]]),
               matrix(c(7.9030, -0.080614, -0.080614, 1.5818), 2))
  expect_identical(ans$value$reml$rounds, 376)
})
