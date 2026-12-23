### One value for each row of coordinates in variogram() (#196) ###
context("Values and coordinates of variogram() (#196)")

g <- expand.grid(x = 1:6, y = 1:6)
set.seed(196)
z <- rnorm(36)
vg <- function(...) variogram(..., plot = 'none')

## The isotropic variogram, from the distances and the differences between all
## the pairs of records. The default radius is a third of the largest distance.
by_pairs <- function(coord, z, R = max(dist(coord)) / 3) {
  d <- as.vector(dist(coord))
  s <- as.vector(dist(as.vector(z)))^2 / 2
  use <- d <= R & !is.na(s)
  d <- signif(d[use], 8)
  data.frame(distance  = sort(unique(d)),
             variogram = as.vector(tapply(s[use], d, mean)),
             N         = as.vector(table(d)))
}
expect_by_pairs <- function(v, coord, z, ...) {
  iso <- with(v$isotropic, data.frame(distance  = signif(distance, 8),
                                      variogram = as.vector(variogram),
                                      N         = as.vector(N)))
  expect_equal(iso, by_pairs(coord, z, ...))
}

## A fit made by hand on the records of g, without the backend: a mean for
## each trait and an effect of three groups. Its residuals are worked out in e.
d <- data.frame(y1 = 10 + z, y2 = 5 - 2 * rev(z), group = factor(rep(1:3, 12)))
u <- cbind(y1 = c(-1, 0, 1), y2 = c(2, -3, 1))
e <- cbind(y1 = d$y1 - 10 - u[d$group, 'y1'], y2 = d$y2 - 5 - u[d$group, 'y2'])
est <- function(value) data.frame(value = value, s.e. = 1)
hand_fit <- function(response, traits = NULL) {
  data <- d                     # where build.mf() looks for it
  mc <- call('remlf90', fixed = as.formula(paste(response, '~ 1')),
             random = ~ group, data = quote(data))
  mf <- build.mf(mc)
  nt <- NCOL(model.response(mf))
  tr <- c('y1', 'y2')[seq_len(nt)]
  eff <- build.effects(mf, NULL, NULL, NULL, list(group = diag(nt)),
                       traits = traits)
  structure(
    list(mf = mf, effects = eff,
         components = list(pedigree = FALSE, spatial = FALSE),
         fixed = list(Intercept = lapply(c(y1 = 10, y2 = 5)[tr], est)),
         ranef = list(group = lapply(tr, function(j) est(u[, j])))),
    class = c('breedR', 'remlf90'))
}

test_that("a z of another length than the rows of coordinates is refused, with both counts (#196)", {
  expect_counts <- function(n, z, coord = g)
    expect_error(vg(coord = coord, z = z),
                 paste0("'z' must be .*one value for each row of coordinates, ",
                        'in the same order: it has length ', n,
                        ' and there are ', nrow(coord), ' rows'))
  expect_counts(35, z[-1])
  expect_counts(35, z[1:35])
  expect_counts(37, c(z, 0))
  expect_counts(72, c(z, z))
  ## divisors of 36, which gave no warning
  expect_counts(12, z[1:12])
  expect_counts(6, z[1:6])
  expect_counts(1, z[1])
  expect_counts(0, numeric(0))
  expect_counts(35, matrix(z[-1]))
  expect_counts(35, Matrix::Matrix(z[-1]))
  expect_counts(72, cbind(z, -z))
  ## a data frame is a list of one column
  expect_counts(1, data.frame(z))
  ## the coordinates are those of the wrong length
  expect_counts(36, z, g[-1, ])
  expect_counts(36, z, rbind(g, c(7, 1)))
})

test_that("z can be a vector, a one-column matrix or Matrix, or a column of a data frame (#196)", {
  ref <- vg(coord = g, z = z)
  expect_by_pairs(ref, g, z)
  expect_identical(vg(coord = g, z = matrix(z)), ref)
  expect_identical(vg(coord = g, z = data.frame(z)$z), ref)
  zM <- Matrix::Matrix(z)
  expect_s4_class(zM, 'dgeMatrix')
  expect_identical(vg(coord = g, z = zM), ref)
  ## mostly zeros: a sparse one
  z0 <- replace(z, -c(3, 10, 20), 0)
  zS <- Matrix::Matrix(z0)
  expect_s4_class(zS, 'dgCMatrix')
  v0 <- vg(coord = g, z = zS)
  expect_by_pairs(v0, g, z0)
  expect_identical(v0, vg(coord = g, z = z0))
  ## a missing value at a known location
  zn <- replace(z, 8, NA)
  expect_by_pairs(vg(coord = g, z = zn), g, zn)
})

test_that("z must be numeric, or logical (#196)", {
  ## The codes of the levels were taken for the values
  f <- factor(rep(c('10', '2', '7'), 12))
  expect_error(vg(coord = g, z = f), "'z' must be numeric or logical: it is of class 'factor'")
  expect_error(vg(coord = g, z = as.character(z)),
               "'z' must be numeric or logical: it is of class 'character'")
  expect_error(vg(coord = g, z = as.list(z)),
               "'z' must be numeric or logical: it is of class 'list'")
  ## TRUE and FALSE are 1 and 0, and a date its number of days
  expect_by_pairs(vg(coord = g, z = z > 0), g, as.numeric(z > 0))
  days <- round(10 * z)
  expect_by_pairs(vg(coord = g, z = as.Date('2026-01-01') + days), g, days)
})

test_that("the residuals of a fit need one row of coordinates each (#196)", {
  fit <- hand_fit('y1')
  expect_equal(unname(residuals(fit)), unname(e[, 'y1']))
  expect_by_pairs(vg(fit, coord = g), g, e[, 'y1'])
  re <- function(n) paste0('one row for each record of the fit, in the same ',
                           'order: there are ', n, ' rows and 36 records')
  expect_error(vg(fit, coord = g[-1, ]), re(35))
  expect_error(vg(fit, coord = g[1:18, ]), re(18))
  expect_error(vg(fit, coord = rbind(g, c(7, 1))), re(37))
  ## the coordinates assigned to the fit
  ok <- short <- fit
  coordinates(ok) <- g
  expect_identical(vg(ok), vg(fit, coord = g))
  ## as an earlier version stored them: coordinates<- refuses them (#346)
  short$coordinates <- g[-1, ]
  expect_error(vg(short), re(35))
  expect_error(vg(short, z = z), 'it has length 36 and there are 35 rows')
  ## coordinates in a list have two elements, not two rows
  expect_identical(vg(fit, coord = as.list(g), R = 3), vg(fit, coord = g, R = 3))
})

test_that("a multi-trait fit needs the values of one trait (#196)", {
  fits <- list(all = hand_fit('cbind(y1, y2)'),
               restricted = hand_fit('cbind(y1, y2)',
                                     list(group = c(y1 = TRUE, y2 = FALSE))))
  expect_false(has_trait_restrictions(fits$all$effects))
  expect_true(has_trait_restrictions(fits$restricted$effects))
  e_of <- list(all = e, restricted = cbind(y1 = e[, 'y1'], y2 = d$y2 - 5))
  re <- "Select one trait and supply its values through 'z', e.g. variogram\\(fit, z = residuals\\(fit\\)\\[, 1\\]\\)"
  for (i in names(fits)) {
    fit <- fits[[i]]
    expect_equal(unname(residuals(fit)), unname(e_of[[i]]))
    expect_error(vg(fit, coord = g), re)
    with_coord <- fit
    coordinates(with_coord) <- g
    expect_error(vg(with_coord), re)
    ## as many rows as residuals: the count alone would not tell
    expect_error(vg(fit, coord = rbind(g, g + 6)), re)
    for (j in 1:2) {
      v <- vg(with_coord, z = residuals(fit)[, j])
      expect_by_pairs(v, g, e_of[[i]][, j])
      expect_identical(v, vg(coord = g, z = residuals(fit)[, j]))
    }
    expect_error(vg(with_coord, z = residuals(fit)),
                 'it has length 72 and there are 36 rows')
  }
  ## one trait written with cbind() is a single-trait fit
  expect_by_pairs(vg(hand_fit('cbind(y1)'), coord = g), g, e[, 'y1'])
})
