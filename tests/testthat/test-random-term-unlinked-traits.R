### Default initial covariances of a random term whose levels do not link the traits (#213) ###
context("Initial covariances of traits that share no level of a random term (#213)")

## Sites as traits: 36 records, 12 in each of three sites, each record observing
## its own site only. block is nested in the sites (four blocks a site, three
## records a block); fam crosses them (each of its six levels has records in
## every site). id, x and y serve the genetic, spatial and generic effects.
sites_213 <- function() {
  set.seed(213)
  site <- rep(1:3, each = 12)
  y <- c(10, 20, 30)[site] + rnorm(36, sd = c(1, 2, 3)[site])
  d <- data.frame(block = factor(paste0('s', site, ':', rep(1:4, each = 3, times = 3))),
                  fam = factor(rep(1:6, 6)), id = 1:36,
                  x = rep(1:6, 6), y = rep(1:6, each = 6))
  for (s in 1:3) d[[paste0('y', s)]] <- ifelse(site == s, y, NA)
  d
}

## Half the variance of each trait over its own records, as the defaults of
## ?default_initial_variance take it when no record observes every trait
halfvar <- function(d, traits = c('y1', 'y2', 'y3'))
  vapply(d[traits], stats::var, 0, na.rm = TRUE)/2

## The default with no zero: each correlation 0.1, two significant digits
start_0.1 <- function(s) {
  m <- 0.1 * sqrt(outer(s, s))
  diag(m) <- s
  unname(signif(m, 2))
}
off <- function(m) row(m) != col(m)

## The parameter file remlf90() would write, without the backend
pf90_of <- function(...) {
  captured <- new.env()
  local_mocked_bindings(
    check_progsf90 = function(...) TRUE,
    write.progsf90 = function(pf90, dir) {
      assign('pf90', pf90, envir = captured)
      stop('parameter file reached')
    },
    .package = 'breedR')
  expect_error(suppressMessages(remlf90(...)), 'parameter file reached')
  par <- captured$pf90$parameter
  list(groups = lapply(par$rangroup, function(g) unname(as.matrix(g$cov))),
       residuals = unname(as.matrix(par$residvar)))
}

test_that("a random term nested in the traits starts with zero covariances; one crossing them, and the genetic, spatial and generic effects, do not (#213)", {
  d <- sites_213()
  ## the design, by hand: no block has records of two sites; every family has
  ## records of all three
  expect_true(all(crossprod(table(d$block, rep(1:3, each = 12)) > 0)[off(diag(3))] == 0))
  expect_true(all(table(d$fam, rep(1:3, each = 12)) > 0))
  ped <- data.frame(self = 1:36, sire = 0, dam = 0)
  par <- pf90_of(cbind(y1, y2, y3) ~ 1, random = ~ block + fam, data = d,
                 genetic = list(model = 'add_animal', pedigree = ped, id = 'id'),
                 spatial = list(model = 'AR', coordinates = d[, c('x', 'y')],
                                rho = c(.5, .5)),
                 generic = list(sp = list(incidence = diag(36), precision = diag(36))))
  s <- halfvar(d)
  expect_length(par$groups, 5L)
  ## block: each site's half variance, and an exact zero for every pair
  block <- par$groups[[1]]
  expect_identical(block[off(block)], rep(0, 6))
  expect_equal(diag(block), unname(signif(s, 2)))
  ## fam, genetic, spatial and generic: the 0.1 correlations, as before
  for (i in 2:5) expect_equal(par$groups[[i]], start_0.1(s))
  ## the residual: zero covariances, as before (#71)
  expect_identical(par$residuals[off(par$residuals)], rep(0, 6))
})

test_that("a single level with records of two traits keeps their covariance (#213)", {
  d <- sites_213()
  ## one more record, of site 2, in block s1:1
  d <- rbind(d, transform(d[1, ], y1 = NA, y2 = 21.5, id = 37))
  s <- halfvar(d)
  block <- pf90_of(cbind(y1, y2, y3) ~ 1, random = ~ block, data = d)$groups[[1]]
  expect_equal(block[1, 2], signif(0.1 * sqrt(s[[1]] * s[[2]]), 2))
  expect_identical(c(block[1, 3], block[2, 3]), c(0, 0))
  expect_equal(diag(block), unname(signif(s, 2)))
})

## Depends on the answer to the question on missing records (see PLAN.md)
test_that("a record without a level does not link the traits it observes (#213)", {
  d <- sites_213()
  ## a record observing sites 1 and 2, with no block
  d <- rbind(d, transform(d[1, ], block = NA, y2 = 21.5, id = 37))
  par <- pf90_of(cbind(y1, y2, y3) ~ 1, random = ~ block, data = d)
  expect_identical(par$groups[[1]][off(diag(3))], rep(0, 6))
  ## the residual covariance of sites 1 and 2 is observed on that record
  expect_true(par$residuals[1, 2] != 0)
})

test_that("the zero default stays positive definite when the sharing is not transitive (#213)", {
  ## t1 with t2 on 20 records (blocks A and B), t2 with t3 on 20 others
  ## (blocks C and D): blocks link t1-t2 and t2-t3, none links t1-t3
  set.seed(3)
  z <- rnorm(40); a <- z + rnorm(40, sd = .3); b <- z + rnorm(40, sd = .3)
  d <- data.frame(t1 = c(a[1:20], rep(NA, 20)), t2 = c(b[1:20], z[21:40]),
                  t3 = c(rep(NA, 20), a[21:40]),
                  block = factor(rep(c('A', 'B', 'C', 'D'), each = 10)))
  s <- halfvar(d, c('t1', 't2', 't3'))
  r12 <- stats::cor(d$t1, d$t2, use = 'complete.obs')
  r23 <- stats::cor(d$t2, d$t3, use = 'complete.obs')
  ## the correlations with a plain zero for t1-t3 are not positive definite
  R0 <- matrix(c(1, r12, 0, r12, 1, r23, 0, r23, 1), 3)
  expect_lt(min(eigen(R0, symmetric = TRUE, only.values = TRUE)$values), 0)

  block <- pf90_of(cbind(t1, t2, t3) ~ 1, random = ~ block, data = d)$groups[[1]]
  expect_identical(block[1, 3], 0)
  expect_gt(min(eigen(block, symmetric = TRUE, only.values = TRUE)$values), 0)
  expect_equal(diag(block), unname(signif(s, 2)))
  ## the linked pairs keep their sign, shrunk by a common factor (bending)
  rho <- c(block[1, 2] / sqrt(block[1, 1] * block[2, 2]),
           block[2, 3] / sqrt(block[2, 2] * block[3, 3]))
  expect_true(all(rho > 0 & rho < c(r12, r23)))
  expect_equal(rho[1] / r12, rho[2] / r23, tolerance = 0.05)
})

test_that("a non-zero initial covariance of traits that share no level warns, naming the term and the traits (#213)", {
  d <- sites_213()
  s <- halfvar(d)
  R <- diag(unname(signif(s, 2)))
  fit_with <- function(G, ...) pf90_of(cbind(y1, y2, y3) ~ 1, random = ~ block,
                                       data = d, var.ini = list(block = G, residuals = R), ...)
  expect_warning(fit_with(start_0.1(s)),
                 "'block'.*y1 and y2, y1 and y3, y2 and y3, so",
                 class = 'breedR_unestimable_covariance')
  ## one pair only
  G <- diag(unname(signif(s, 2))); G[1, 3] <- G[3, 1] <- 0.1 * sqrt(G[1, 1] * G[3, 3])
  expect_warning(par <- fit_with(G), "'block' has records of both traits of y1 and y3, so")
  ## the value is kept as given
  expect_equal(par$groups[[1]], G)
  ## zeros: no warning
  expect_warning(fit_with(diag(unname(signif(s, 2)))), NA)
  ## a pair that shares a level: no warning
  d2 <- rbind(d, transform(d[1, ], y1 = NA, y2 = 21.5, id = 37))
  G <- diag(unname(signif(halfvar(d2), 2))); G[1, 2] <- G[2, 1] <- 0.1 * sqrt(G[1, 1] * G[2, 2])
  expect_warning(pf90_of(cbind(y1, y2, y3) ~ 1, random = ~ block, data = d2,
                         var.ini = list(block = G, residuals = R)), NA)
  ## an effect left out of a trait: only its active traits are named
  G <- start_0.1(s)
  expect_warning(fit_with(G, traits = list(block = c('y1', 'y3'))),
                 "both traits of y1 and y3, so")
})

test_that("the fits of an AR rho grid muffle the warning, which the grid's own call gives (#213)", {
  w <- structure(class = c('breedR_unestimable_covariance', 'warning', 'condition'),
                 list(message = 'cannot be estimated', call = NULL))
  expect_warning(eval_rho_fit(quote(warning(w)), environment()), NA)
})
