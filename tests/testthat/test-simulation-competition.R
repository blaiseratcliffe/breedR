## Competition models simulated by breedR.sample.phenotype() without a
## permanent environmental competition effect (#193) and without a spatial
## effect (#192). The competition values are rebuilt here from the row and the
## column of each tree in the returned data, with no breedR function.

skip_if_not_installed('spam')
skip_if_not_installed('MASS')

S <- matrix(c(2, -1, -1, 2), 2, 2)

## the genetic component of a competition model
comp <- function(..., Nparents = c(5, 5))
  list(model = 'competition', Nparents = Nparents, sigma2_a = S,
       check.factorial = FALSE, ...)

sim <- function(genetic, ..., seed = 1) {
  set.seed(seed)
  breedR.sample.phenotype(fixed = c(mu = 10, x = 2), genetic = genetic, ...)
}

ar  <- function(grid) list(model = 'AR', grid.size = grid, rho = c(.5, .8),
                           sigma2_s = 1)
spl <- function(grid) list(model = 'splines', grid.size = grid,
                           n.knots = c(3, 3), sigma2_s = 1)

msg_of <- function(expr) tryCatch({expr; 'no error'}, error = conditionMessage)

## Sum over the (up to eight) neighbours of each tree of their values, weighted
## by the inverse of the distance and scaled to unit sum of squares
neighbour_sum <- function(row, col, value) {
  vapply(seq_along(row), function(i) {
    d2 <- (row - row[i])^2 + (col - col[i])^2
    nb <- which(d2 > 0 & d2 <= 2)
    w  <- 1 / sqrt(d2[nb])
    sum(w * value[nb]) / sqrt(sum(w^2))
  }, 0)
}

## The offspring stand one in each cell of the grid, their competition values
## are those of their neighbours there, and the phenotype adds up. The
## founders have no position.
expect_competition <- function(dat, grid, pos = c('Var1', 'Var2'), pec) {
  off <- !is.na(dat$sire) | !is.na(dat$dam)
  expect_true(all(is.na(dat[!off, c(pos, 'wnc', 'phenotype')])))
  o <- dat[off, ]
  expect_equal(nrow(o), prod(grid))
  expect_setequal(paste(o[[pos[1]]], o[[pos[2]]]),
                  outer(seq_len(grid[1]), seq_len(grid[2]), paste))
  expect_equal(o$wnc, neighbour_sum(o[[pos[1]]], o[[pos[2]]], o$BV2))
  total <- 10 + 2 * o$X.x + o$BV1 + o$wnc + o$resid
  if (!is.null(o$spatial)) total <- total + o$spatial
  expect_identical(c('pec', 'wnp') %in% names(dat), c(pec, pec))
  if (pec) {
    expect_equal(o$wnp, neighbour_sum(o[[pos[1]]], o[[pos[2]]], o$pec))
    total <- total + o$wnp
  }
  expect_equal(o$phenotype, total)
  ## control: the positions of other trees do not give these values
  s <- c(2:nrow(o), 1)
  expect_false(isTRUE(all.equal(
    o$wnc, neighbour_sum(o[[pos[1]]][s], o[[pos[2]]][s], o$BV2))))
}

test_that("a competition model without pec is simulated without that effect (#193)", {
  grid <- c(6, 5)
  absent <- list(list(), list(pec = FALSE),
                 list(pec = list(present = FALSE)),
                 list(pec = list(present = FALSE, var.ini = 1)))
  for (spatial in list(ar(grid), spl(grid))) {
    ## the same draws up to the pec effect
    ref <- sim(comp(pec = 0.5), spatial = spatial)
    before <- names(ref)[seq_len(match('wnc', names(ref)))]
    dat <- lapply(absent, function(p)
      tryCatch(sim(do.call(comp, p), spatial = spatial), error = identity))
    for (d in dat) {
      expect_s3_class(d, 'data.frame')
      if (!is.data.frame(d)) next
      expect_identical(names(d), c(before, 'resid', 'phenotype'))
      expect_identical(d[before], ref[before])
      expect_competition(d, grid, pec = FALSE)
    }
  }
})

test_that("a pec effect that is asked for is simulated as before, and pec = 0 is refused (#193)", {
  grid <- c(6, 5)
  d <- sim(comp(pec = 0.5), spatial = ar(grid))
  expect_competition(d, grid, pec = TRUE)
  expect_identical(
    d, sim(comp(pec = list(present = TRUE, var.ini = 0.5)), spatial = ar(grid)))
  expect_match(msg_of(sim(comp(pec = 0), spatial = ar(grid))),
               'pec must be either list, a logical value or a positive number')
  expect_match(msg_of(sim(comp(pec = TRUE), spatial = ar(grid))),
               'var.ini must be specified for pec as well')
})
