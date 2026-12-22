### plot(fit, 'fullspatial') of a splines fit follows the fit's autofill (#256)

quiet <- function(e) suppressWarnings(suppressMessages(e))

set.seed(256)
gap   <- expand.grid(x = c(1:15, 18:30), y = 1:10)
stray <- expand.grid(x = 1:30, y = 1:10)
stray$x[7] <- 5.5
trait <- function(d) 10 + sin(d$x / 5) + cos(d$y / 3) + rnorm(nrow(d), sd = .5)
gap$phe   <- trait(gap)
stray$phe <- trait(stray)

fit_splines <- function(d, autofill)
  quiet(remlf90(phe ~ 1, data = d, method = 'em',
                spatial = list(model = 'splines', coord = d[, c('x', 'y')],
                               n.knots = c(4, 3), autofill = autofill)))

## The lines drawn; and at the positions of the records, the fitted values
## less the intercept, which come from the backend's solutions through the
## incidence matrix of the records
expect_drawn <- function(fit, d, x, y) {
  p <- plot(fit, 'fullspatial')$data
  at <- expand.grid(x = x, y = y)
  expect_equal(p[c('x', 'y')], at, check.attributes = FALSE)
  rec <- match(paste(d$x, d$y), paste(p$x, p$y))
  expect_false(anyNA(rec))
  expect_equal(p$z[rec], unname(fitted(fit)) - fixef(fit)$Intercept[[1]],
               tolerance = 1e-6)
}

test_that("a fit with autofill = FALSE draws the observed lines (#256)", {
  expect_drawn(fit_splines(gap, FALSE), gap, c(1:15, 18:30), 1:10)
})

test_that("a fit with autofill = FALSE and a position off the grid is drawn (#256)", {
  expect_drawn(fit_splines(stray, FALSE), stray, c(1:5, 5.5, 6:30), 1:10)
})

test_that("a fit with autofill = TRUE draws the empty lines as well", {
  expect_drawn(fit_splines(gap, TRUE), gap, 1:30, 1:10)
})
