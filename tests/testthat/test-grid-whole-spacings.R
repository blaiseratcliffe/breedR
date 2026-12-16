#### Context: grid positions off the spacing, and rounding error (#190, #209) ####
context("Grid positions that are not a whole number of spacings apart")

## With autofill = TRUE the grid builder takes the spacing of each coordinate
## from the positions and fills the empty lines. A position that is not a
## whole number of spacings from its neighbours used to become a line of its
## own and halve the spacing (#190); positions that differ by rounding error
## made a spacing of that size and asked for billions of lines (#209).

## A 30 x 7 grid with unit spacing, one tree per position (seven lines are
## the fewest the splines model takes). A position between
## two lines passes the check of regular spacing from 21 lines upwards.
g30 <- expand.grid(x = 1:30, y = 1:7)
moved <- function(g, i, v, col = 'x') { g[[col]][i] <- v; g }
cd1 <- moved(g30, 5, 5.5)                        # tree at (5, 1) moved to 5.5

## An 8 x 8 trial at 3 m x 3 m held in map coordinates at 30 degrees to the
## map axes, turned back into rows and columns by moving the origin to the
## first tree and rotating (#209). The columns are at 0, 3, ..., 21 up to
## about 1e-10, and all 64 values of x differ.
rot <- local({
  g <- expand.grid(col = 0:7, row = 0:7)
  th <- 30 * pi / 180
  E <- 500000  + cos(th) * 3 * g$col - sin(th) * 3 * g$row
  N <- 4500000 + sin(th) * 3 * g$col + cos(th) * 3 * g$row
  list(origin = data.frame(x = cos(th) * (E - E[1]) + sin(th) * (N - N[1]),
                           y = -sin(th) * (E - E[1]) + cos(th) * (N - N[1])),
       ## the same, rotated without moving the origin first
       map = data.frame(x = cos(th) * E + sin(th) * N,
                        y = -sin(th) * E + cos(th) * N),
       col = g$col, row = g$row)
})

re_off <- 'not a whole number of spacings'
re_rnd <- 'If positions differ only by rounding error, round the coordinates first'

test_that("the fixtures are what the tests assume", {
  ## the stray passes the check of regular spacing on 30 lines
  q <- quantile(diff(sort(unique(cd1$x))), REGULAR_GRID_QUANTILE_RANGE)
  expect_equal(unname(q), c(1, 1))
  ## 64 different x for 8 columns, each within 1e-9 of its column
  expect_equal(length(unique(rot$origin$x)), 64L)
  expect_lt(max(abs(rot$origin$x - 3 * rot$col)), 1e-9)
  expect_lt(max(abs(rot$origin$y - 3 * rot$row)), 1e-9)
  ## without moving the origin: 16 different x, refused today by the check
  ## of regular spacing with advice to use autofill = FALSE
  expect_equal(length(unique(rot$map$x)), 16L)
})

test_that("a position that is not a whole number of spacings from its neighbours is refused, naming it (#190)", {
  ## between two lines
  expect_error(build_grid(cd1),
               paste0(re_off, ' \\(1\\) apart: 5 and 5\\.5, 5\\.5 and 6\\.'))
  ## half a step beyond the last line
  expect_error(build_grid(moved(g30, 30, 30.5)), '30 and 30\\.5\\.')
  ## 0.3 of a step
  expect_error(build_grid(moved(g30, 5, 5.3)), '5 and 5\\.3, 5\\.3 and 6\\.')
  ## the first line moved half a step out
  expect_error(build_grid(moved(g30, which(g30$x == 1), 0.5)), '0\\.5 and 2\\.')
  ## in the second coordinate
  expect_error(build_grid(moved(expand.grid(x = 1:5, y = 1:30), 7, 2.25, 'y')),
               paste0('columns are ', re_off, ' \\(1\\) apart: 2 and 2\\.25'))
  ## a gap of one spacing and a half, on a 10 x 10 grid: filled with one line
  ## at a spacing of 0.5 before
  g <- expand.grid(x = 1:10, y = 1:10)
  g$x[g$x >= 6] <- g$x[g$x >= 6] + 0.5
  expect_error(build_grid(g), '5 and 6\\.5\\.')
  ## two such gaps: both are named
  expect_error(build_grid(expand.grid(x = c(1:5, 6.5, 7.5, 9:15), y = 1:3)),
               '5 and 6\\.5, 7\\.5 and 9\\.')
  ## the message does not send to autofill = FALSE, which keeps the stray
  msg <- tryCatch(build_grid(cd1), error = conditionMessage)
  expect_false(grepl('autofill', msg))
})

test_that("every function that builds a grid with autofill refuses it: competition, AR, blocks, splines, variogram() and neighbour_residuals() (#190)", {
  re <- paste0(re_off, ' \\(1\\) apart: 5 and 5\\.5')
  set.seed(190)
  z <- rnorm(210)
  expect_error(competition(cd1, covariance = Matrix::Diagonal(210), decay = 1), re)
  expect_error(permanent_environmental_competition(cd1, decay = 1), re)
  expect_error(breedr_ar(cd1, rho = c(.8, .8)), re)
  expect_error(breedr_blocks(cd1, id = ceiling(cd1$x / 6)), re)
  expect_error(breedr_splines(cd1), re)
  expect_error(variogram(coord = cd1, z = z, plot = 'none'), re)
  expect_error(neighbour_residuals(coord = cd1, z = z), re)
})

test_that("with autofill = FALSE a position off the grid is taken as before (#190)", {
  ## The positions are the lines, in order; the spacing is the smallest one
  gr <- build_grid(cd1, autofill = FALSE)
  xl <- c(1:5, 5.5, 6:30)                          # 31 lines, written out
  expect_equal(unname(gr$length), c(31, 7))
  expect_equal(unname(gr$step), c(0.5, 1))
  expect_equal(unname(gr$origin), c(1, 1))
  expect_equal(gr$idx, match(cd1$x, xl) + (cd1$y - 1) * 31)
  expect_error(breedr_ar(cd1, rho = c(.8, .8), autofill = FALSE), NA)
  expect_error(breedr_blocks(cd1, id = ceiling(cd1$x / 6), autofill = FALSE), NA)
})

test_that("positions that differ by rounding error are refused before any line is filled (#209)", {
  ## The filling would ask for about 9e10 lines. If fill_hole() is reached
  ## the test stops there, without allocating them.
  local_mocked_bindings(fill_hole = function(...) stop('fill_hole() was reached'),
                        .package = 'breedR')
  set.seed(209)
  z <- rnorm(64)
  for (coord in rot[c('origin', 'map')]) {
    msg <- tryCatch(build_grid(coord), error = conditionMessage)
    expect_match(msg, re_rnd)
    ## the rounding is reported, not the positions off the grid
    expect_false(grepl(re_off, msg))
    expect_false(grepl('autofill', msg))
  }
  expect_error(build_grid(rot$origin),
               'The two closest rows, .* are 3.24e-11 apart, so the grid would need 6.49e\\+11 rows for 64 different positions')
  co <- rot$origin
  expect_error(loc_grid(co, autofill = TRUE), re_rnd)
  expect_error(competition(co, covariance = Matrix::Diagonal(64), decay = 1), re_rnd)
  expect_error(breedr_ar(co, rho = c(.5, .5)), re_rnd)
  expect_error(breedr_blocks(co, id = rot$col %/% 4), re_rnd)
  expect_error(breedr_splines(co), re_rnd)
  expect_error(variogram(coord = co, z = z, plot = 'none'), re_rnd)
  expect_error(neighbour_residuals(coord = co, z = z), re_rnd)
  ## a single tree 1e-9 off its line
  expect_error(build_grid(moved(g30, 5, 5 + 1e-9)), re_rnd)
  ## offsets that are themselves evenly spaced: every gap is a whole number
  ## of 2^-30, so only the size of the grid gives them away (1.07e9 lines)
  xs <- sort(as.vector(outer(c(0, 2^-30, 2^-29), 1:6, '+')))
  expect_error(fill_holes(xs, 'rows'), re_rnd)
})

test_that("a grid of up to max(1e4, 100 lines per position) is built, a larger one refused (#209)", {
  ## The bound is max(MAX_GRID_LINES, MAX_GRID_LINES_PER_POSITION times the
  ## number of different positions), 1e4 and 100.
  ## 6 positions with 9994 empty lines between them: 10000 lines, the bound
  expect_equal(fill_holes(c(1:5, 10000), 'rows'), 1:10000)
  ## 151 positions: the bound is 15100 lines
  expect_equal(fill_holes(c(1:150, 15100), 'rows'), 1:15100)
  expect_error(fill_holes(c(1:150, 15102), 'rows'),
               'would need 15102 rows for 151 different positions, more than the 15100 that breedR builds')
  ## 10002 lines, above the bound
  expect_error(fill_holes(c(1:5, 10002), 'rows'),
               paste0('The two closest rows, 1 and 2, are 1 apart, so the grid would ',
                      'need 10002 rows for 6 different positions, more than the 10000 ',
                      'that breedR builds\\. ', re_rnd, '\\.'))
  ## A valid sparse grid above the bound, such as two blocks 15000 lines
  ## apart, is refused too (main built it); the message gives the size it
  ## would need, and names rounding error only as a possible cause
  expect_error(build_grid(expand.grid(x = c(1:20, 15001:15020), y = 1:10)),
               paste0('^The two closest rows, 1 and 2, are 1 apart, so the grid would ',
                      'need 15020 rows for 40 different positions, more than the 10000 ',
                      'that breedR builds\\. ', re_rnd, '\\.$'))
})

test_that("the rounded coordinates give the trial's grid (#209)", {
  gr <- build_grid(round(rot$origin, 6))
  expect_equal(unname(gr$length), c(8, 8))
  expect_equal(unname(gr$step), c(3, 3))
  expect_equal(unname(gr$origin), c(0, 0))
  expect_equal(gr$idx, rot$col + 1 + 8 * rot$row)
})

## A small layout with an empty line in each direction and different spacings:
## x lines 1 to 6 (4 is empty), y lines 10 to 25 every 3 (16 is empty). Five
## lines with four differences are the fewest that pass the check of regular
## spacing with one gap.
xl <- 1:6
yl <- seq(10, 25, by = 3)
lay <- expand.grid(x = c(1, 2, 3, 5, 6), y = c(10, 13, 19, 22, 25))
idx_hand <- function(co, xl, yl) match(co$x, xl) + (match(co$y, yl) - 1) * length(xl)

expect_grid <- function(gr, co, xl, yl) {
  expect_equal(unname(gr$length), c(length(xl), length(yl)))
  expect_equal(unname(gr$origin), c(xl[1], yl[1]))
  expect_equal(unname(gr$step), c(xl[2] - xl[1], yl[2] - yl[1]))
  expect_equal(gr$idx, idx_hand(co, xl, yl))
}

test_that("valid grids are built as before: gaps, different spacings, row order, large coordinates (#190, #209)", {
  expect_grid(build_grid(lay), lay, xl, yl)
  expect_equal(loc_grid(lay, autofill = TRUE), list(x = xl, y = yl))
  ## another row order
  set.seed(1)
  o <- sample(nrow(lay))
  expect_grid(build_grid(lay[o, ]), lay[o, ], xl, yl)
  ## spacings of 2 and 3, origin at map coordinates
  big <- data.frame(x = 500000 + 2 * (lay$x - 1), y = 4500000 + (lay$y - 10))
  expect_grid(build_grid(big), big, 500000 + 2 * (xl - 1), 4500000 + yl - 10)
  ## a wide gap: 295 empty lines
  wide <- expand.grid(x = c(1:5, 300:305), y = 1:3)
  expect_grid(build_grid(wide), wide, 1:305, 1:3)
  ## replicates at one position
  rep2 <- rbind(lay, lay[3, ])
  expect_grid(build_grid(rep2), rep2, xl, yl)
  ## the two layouts of test-spatial.R
  expect_equal(loc_grid(data.frame(x = c(1:3, 5:8), y = c(1:2, 5:9)), TRUE),
               list(x = 1:8, y = 1:9))
})

test_that("factor and character coordinates are read by value and give the same grid (#139)", {
  fc <- data.frame(x = factor(lay$x), y = as.character(lay$y))
  nc <- normalise_coordinates(fc, 'spatial component')
  expect_grid(build_grid(nc), lay, xl, yl)
})

test_that("records without a position, and clones, do not change the grid of the others (#179, #107)", {
  ## Competition weights on the layout, from the definition: a neighbour is
  ## at most one line away in each direction, its weight is 1/d with d the
  ## distance (spacing 1 along x, 3 along y), scaled so that the squares add
  ## up to one. Empty lines are lines: no neighbours across x = 4 or y = 16.
  li <- cbind(match(lay$x, xl), match(lay$y, yl))
  n <- nrow(lay)
  W <- matrix(0, n, n)
  for (i in 1:n) for (j in 1:n) {
    dl <- abs(li[i, ] - li[j, ])
    if (i != j && all(dl <= 1)) W[i, j] <- 1 / sqrt(sum((dl * c(1, 3))^2))
  }
  W <- W / sqrt(rowSums(W^2))
  dmat <- function(m) unname(as.matrix(m))
  comp <- competition(lay, covariance = Matrix::Diagonal(n), decay = 1)
  expect_equal(dmat(model.matrix(comp)), W)
  ## a record without a position, in the middle: a zero row and column
  na <- rbind(lay[1:7, ], data.frame(x = NA, y = NA), lay[8:n, ])
  comp <- competition(na, covariance = Matrix::Diagonal(n + 1), decay = 1)
  Wn <- rbind(cbind(W, 0), 0)[c(1:7, n + 1, 8:n), c(1:7, n + 1, 8:n)]
  expect_equal(dmat(model.matrix(comp)), Wn)
  ## clones: two records of one individual sum their weights (#107)
  ped <- suppressWarnings(build_pedigree(1:3, data = data.frame(self = 1:24, dad = 0, mum = 0)))
  id <- c(1:24, 1)
  inc <- dmat(model.matrix(additive_genetic_competition(ped, lay, id, 1)))
  expect_equal(inc, W %*% outer(id, 1:24, '=='))
})

test_that("a gap on a spacing that is not exact in binary is filled (#190)", {
  ## Lines at 0.3 + 0.7 * (0:6) and 0.1 * (1:4); 0.3 + 0.7 * 3 and 0.3 are
  ## empty. The differences are 0.7 up to rounding, some a little above:
  ## before, each was taken for a hole, and the grid stopped with "There is a
  ## hole ... not a multiple" or "factor level ... is duplicated".
  xl2 <- 0.3 + 0.7 * (0:6)
  yl2 <- 0.1 * (1:4)
  co <- expand.grid(x = xl2[-4], y = yl2)
  gr <- build_grid(co)
  expect_equal(unname(gr$length), c(7, 4))
  expect_equal(unname(gr$step), c(0.7, 0.1))
  expect_equal(gr$idx, match(round((co$x - 0.3) / 0.7), 0:6) +
                         (match(round(co$y / 0.1), 1:4) - 1) * 7)
})
