### plot(fit, 'fullspatial') of an AR fit draws the value of each record at the
### position of the record, also when the lines are not evenly spaced (#320)

quiet <- function(e) suppressWarnings(suppressMessages(e))

set.seed(320)
trait <- function(d) 10 + sin(d$x / 4) + cos(d$y / 3) + rnorm(nrow(d))
trials <- list(
  gap_x  = expand.grid(x = c(1:15, 18:30), y = 1:10),
  gap_xy = expand.grid(x = c(1:4, 6:12), y = c(1:7, 9:14)),
  stray  = expand.grid(x = 1:30, y = 1:10))
trials$stray$x[7] <- 5.5
trials <- lapply(trials, function(d) cbind(d, phe = trait(d)))

fit_ar <- function(d, autofill, rho = c(.5, .5))
  quiet(remlf90(phe ~ 1, data = d, method = 'em',
                spatial = list(model = 'AR', coord = d[, c('x', 'y')],
                               rho = rho, autofill = autofill)))

## The lines drawn, and the value at the position of each record: the solution
## that the backend wrote for its level of the spatial effect, the second one,
## and the fitted value less the intercept
expect_drawn <- function(fit, d, x, y) {
  p <- plot(fit, 'fullspatial')$data
  expect_equal(p[c('x', 'y')], expand.grid(x = x, y = y), check.attributes = FALSE)
  s <- read.table(file.path(fit$reml$dir, 'solutions'), skip = 1)
  s <- s[s[[2]] == 2, ]
  level <- match(d$x, x) + length(x) * (match(d$y, y) - 1)
  rec <- match(paste(d$x, d$y), paste(p$x, p$y))
  expect_equal(p$z[rec], s[[4]][match(level, s[[3]])], tolerance = 1e-6)
  expect_equal(p$z[rec], unname(fitted(fit)) - fixef(fit)$Intercept[[1]],
               tolerance = 1e-6)
}

test_that("a fit with autofill = FALSE draws each value at its record (#320)", {
  expect_drawn(fit_ar(trials$gap_x, FALSE), trials$gap_x, c(1:15, 18:30), 1:10)
  expect_drawn(fit_ar(trials$gap_xy, FALSE), trials$gap_xy, c(1:4, 6:12), c(1:7, 9:14))
  expect_drawn(fit_ar(trials$stray, FALSE), trials$stray, c(1:5, 5.5, 6:30), 1:10)
})

test_that("a fit over several rho draws each value at its record (#320)", {
  expect_drawn(fit_ar(trials$gap_xy, FALSE, rbind(c(.5, .5), c(.8, .8))),
               trials$gap_xy, c(1:4, 6:12), c(1:7, 9:14))
})

test_that("a fit with autofill = TRUE draws the empty lines as well", {
  expect_drawn(fit_ar(trials$gap_xy, TRUE), trials$gap_xy, 1:12, 1:14)
})
