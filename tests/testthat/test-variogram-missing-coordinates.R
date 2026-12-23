### Observations without a location in variogram() (#178) ###
context("Observations without a location in variogram() (#178)")

g <- expand.grid(x = 1:6, y = 1:6)
set.seed(178)
z <- rnorm(36)
vg <- function(...) variogram(..., plot = 'none')
left_out <- function(n)
  paste0('^', n, if (n == 1) ' observation was' else ' observations were',
         ' left out of the variogram for lack of a location')

## The isotropic variogram, from the distances and the differences between all
## the pairs of located records. The default radius is a third of the largest
## distance between them.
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

## Some coordinates of g made missing, and the rows that lose their location
lost <- list(
  one_coordinate    = list(coord = replace(g, cbind(1, 1), NA), rows = 1),
  two_rows_both     = list(coord = replace(g, cbind(c(1, 1, 2, 2), 1:2), NA),
                           rows = 1:2),
  two_rows_one_each = list(coord = replace(g, cbind(c(1, 9), 1:2), NA),
                           rows = c(1, 9)))

test_that("observations without a complete coordinate are left out, and counted (#178)", {
  for (case in lost) {
    co <- case$coord
    k <- case$rows
    n <- length(k)
    expect_identical(which(!complete.cases(co)), as.integer(k))
    expect_message(v <- vg(coord = co, z = z), left_out(n))
    ## the pairs of the other records, and the call without those rows
    expect_by_pairs(v, g[-k, ], z[-k])
    expect_identical(v, vg(coord = g[-k, ], z = z[-k]))
    expect_message(v2 <- vg(coord = as.matrix(co), z = Matrix::Matrix(z), R = 3),
                   left_out(n))
    expect_by_pairs(v2, g[-k, ], z[-k], R = 3)
    expect_identical(v2, vg(coord = g[-k, ], z = z[-k], R = 3))
  }
  ## a missing value at a known location is not counted
  zn <- replace(z, c(1, 20), NA)
  expect_message(v <- vg(coord = lost$one_coordinate$coord, z = zn), left_out(1))
  expect_by_pairs(v, g[-1, ], zn[-1])
})

test_that("two located observations at one position are still refused (#178)", {
  co <- lost$two_rows_both$coord
  co[3, ] <- co[4, ]
  expect_error(suppressMessages(vg(coord = co, z = z)),
               'More than one observation detected')
})

test_that("z of another length is refused also with missing coordinates (#178)", {
  ## z[located] would fill a short z with NA up to the number of located
  ## records, and the values would be at other locations
  for (case in lost)
    for (w in list(z[-case$rows], z[1:35], z[1:6], z[1], c(z, z)))
      expect_error(vg(coord = case$coord, z = w),
                   paste0('it has length ', length(w), ' and there are 36 rows'))
})

test_that("complete coordinates give no message (#178)", {
  expect_silent(v <- vg(coord = g, z = z))
  expect_by_pairs(v, g, z)
  expect_silent(vg(coord = g, z = replace(z, 8, NA)))
})

## Fits made by hand, without the backend: a mean of 10, breeding values a if
## there is a pedigree, and a spatial effect with the values u for the columns
## of its incidence matrix
hand_fit <- function(y, spatial = NULL, u = 0, pedigree = NULL, a = 0) {
  data <- data.frame(y = y)     # where build.mf() looks for it
  mf <- build.mf(call('remlf90', fixed = y ~ 1, data = quote(data)))
  checked <- function(what, spec)
    do.call(what, c(spec, list(data = data, response = y, var.ini = 1)))
  if (!is.null(spatial)) spatial <- checked('check_spatial', spatial)
  genetic <- if (!is.null(pedigree))
    checked('check_genetic', list(model = 'add_animal', pedigree = pedigree,
                                  id = pedigree$self))
  eff <- build.effects(mf, genetic, spatial, NULL,
                       list(genetic = matrix(1), spatial = matrix(1)))
  est <- function(value) list(data.frame(value = value, s.e. = 1))
  structure(
    list(mf = mf, effects = eff,
         components = list(pedigree = !is.null(genetic),
                           spatial = !is.null(spatial)),
         fixed = list(Intercept = est(10)),
         ranef = c(if (!is.null(genetic)) list(genetic = est(a)),
                   if (!is.null(spatial)) list(spatial = est(u)))),
    class = c('breedR', 'remlf90'))
}

## e are the residuals worked out by hand; k the rows without a location
expect_located_variogram <- function(fit, grid, e, k, ...) {
  expect_equal(unname(residuals(fit)), e)
  expect_message(v <- vg(fit, ...), left_out(length(k)))
  expect_by_pairs(v, grid[-k, ], e[-k])
  expect_identical(v, vg(coord = grid[-k, ], z = residuals(fit)[-k]))
}

test_that("a fit with a missing coordinate has a variogram: AR, blocks, splines and no spatial effect (#178)", {
  y <- 10 + z
  set.seed(1)
  u <- rnorm(36)
  bl <- rep(1:4, 9)
  for (case in lost) {
    co <- case$coord
    k <- case$rows
    located <- !seq_len(36) %in% k
    ## the cells of the grid are in the order of g, and a record without a
    ## location has no spatial effect
    ar <- hand_fit(y, list(model = 'AR', coordinates = co, rho = c(.5, .5)), u)
    expect_located_variogram(ar, g, z - u * located, k)
    ## the block is known without the location
    blk <- hand_fit(y, list(model = 'blocks', coordinates = co, id = bl), u[1:4])
    expect_located_variogram(blk, g, z - u[bl], k)
    ## the splines at any location add up to one
    spl <- list(model = 'splines', coordinates = co, n.knots = c(2, 2))
    n.spl <- ncol(model.matrix(hand_fit(y, spl)$effects$spatial)[[1]])
    spl <- hand_fit(y, spl, rep(3, n.spl))
    expect_located_variogram(spl, g, z - 3 * located, k)
    expect_located_variogram(hand_fit(y), g, z, k, coord = co)
    expect_located_variogram(hand_fit(y), g, z, k, coord = as.list(co))
  }
})

test_that("the founders of a genetic and spatial model are left out (#178)", {
  ## four founders, not planted, and their 36 offspring on the grid
  ped <- data.frame(self = 1:40,
                    sire = c(rep(NA, 4), rep(1:2, 18)),
                    dam  = c(rep(NA, 4), rep(3:4, each = 18)))
  co <- rbind(data.frame(x = rep(NA, 4), y = NA), g)
  set.seed(2)
  a <- rnorm(40)
  u <- rnorm(36)
  e <- rnorm(40)
  fit <- hand_fit(10 + a + c(rep(0, 4), u) + e,
                  list(model = 'AR', coordinates = co, rho = c(.5, .5)), u,
                  ped, a)
  expect_located_variogram(fit, co, e, 1:4)
})
