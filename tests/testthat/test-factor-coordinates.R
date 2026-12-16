## Coordinates given as factors are read by their labels, not their level
## codes; a factor or character coordinate that is not a number is refused;
## missing coordinates are left as they were (#139).

## A grid with a gap: column x = 4 is empty, rows are 10 apart.
## The expected values are the numbers themselves, written out.
gap_num <- data.frame(x = rep(c(1, 2, 3, 5, 6, 7), times = 3),
                      y = rep(c(10, 20, 30), each = 6))
## As factors: the level codes are 1 to 6 and 1 to 3, which close the gap.
gap_fac <- data.frame(x = factor(gap_num$x), y = factor(gap_num$y))

test_that("normalise_coordinates() reads a factor by its labels (#139)", {
  res <- normalise_coordinates(gap_fac, 'spatial component')
  expect_identical(res$x, rep(c(1, 2, 3, 5, 6, 7), 3))
  expect_identical(res$y, rep(c(10, 20, 30), each = 6))
  ## labels out of numeric order, with an unused level
  res <- normalise_coordinates(
    data.frame(x = factor(gap_num$x, levels = c('7', '6', '5', '4', '3', '2', '1')),
               y = factor(gap_num$y, levels = c('30', '20', '10'))), 'w')
  expect_identical(res, gap_num)
  ## decimal labels
  res <- normalise_coordinates(
    data.frame(x = factor(c('0.5', '1.5', '3.5')), y = c(1, 2, 3)), 'w')
  expect_identical(res$x, c(0.5, 1.5, 3.5))
})

test_that("a factor or character coordinate that is not a number is refused, by column and value (#139)", {
  msg <- "column 'x' has values that are not numbers: 'a', 'b'"
  expect_error(normalise_coordinates(
    data.frame(x = factor(c('a', 'b')), y = c(1, 2)), 'spatial component'),
    msg, fixed = TRUE)
  expect_error(normalise_coordinates(
    data.frame(x = c('a', 'b'), y = c(1, 2)), 'spatial component'),
    msg, fixed = TRUE)
  ## Only the values that are not numbers are named
  expect_error(normalise_coordinates(
    data.frame(x = c(1, 2, 3), y = factor(c('1', 't5', '3'))), 'genetic component'),
    "Argument coordinates in the genetic component: column 'y' has values that are not numbers: 't5'",
    fixed = TRUE)
  ## The string "NA" is not a missing value: as.numeric() warns on it
  expect_error(normalise_coordinates(
    data.frame(x = c('1', 'NA'), y = c(1, 2)), 'w'),
    "not numbers: 'NA'", fixed = TRUE)
})

test_that("character numbers are read by value, and missing coordinates stay missing (#139)", {
  ## character numbers convert by value, silently
  expect_silent(res <- normalise_coordinates(
    data.frame(x = c('1', '2', '4'), y = c(' 10', '10 ', '3e1')), 'w'))
  expect_identical(res, data.frame(x = c(1, 2, 4), y = c(10, 10, 30)))
  ## NA in a numeric, character or factor column, and a blank string, stay NA
  expect_silent(res <- normalise_coordinates(
    data.frame(x = c(1, NA, 4, 5),
               y = c('10', NA, '', '  ')), 'w'))
  expect_identical(res, data.frame(x = c(1, NA, 4, 5),
                                   y = c(10, NA, NA, NA)))
  expect_silent(res <- normalise_coordinates(
    data.frame(x = factor(c('1', NA, '2')), y = c(1, 2, 3)), 'w'))
  expect_identical(res$x, c(1, NA, 2))
  ## An NA level (addNA(), factor(..., exclude = NULL)) and a blank level are
  ## missing coordinates, read through the labels
  expect_silent(res <- normalise_coordinates(
    data.frame(x = addNA(factor(c('1', NA, '2'))), y = c(1, 2, 3)), 'w'))
  expect_identical(res$x, c(1, NA, 2))
  expect_silent(res <- normalise_coordinates(
    data.frame(x = factor(c('1', '', '2', '')), y = c(1, 2, 3, 4)), 'w'))
  expect_identical(res$x, c(1, NA, 2, NA))
})

check_sp <- function(model, coord, ...)
  check_spatial(model = model, coordinates = coord, var.ini = 1,
                response = seq_len(nrow(coord)), ...)
build_sp <- function(spec) do.call(paste0('breedr_', tolower(spec$model)), spec)

test_that("AR, splines and blocks get the grid of the labels (#139)", {
  ## AR: gapped grid, the column of each record is its cell of the filled-in
  ## 7 x 3 grid, written out (x = 1..7, y = 10, 20, 30)
  ar_f <- build_sp(check_sp('AR', gap_fac, rho = c(.5, .5)))
  ar_n <- build_sp(check_sp('AR', gap_num, rho = c(.5, .5)))
  B <- as.matrix(model.matrix(ar_f))
  expect_identical(ncol(B), 21L)
  expect_identical(unname(apply(B, 1, which.max)),
                   c(1L, 2L, 3L, 5L, 6L, 7L, 8L, 9L, 10L, 12L, 13L, 14L, 15L, 16L, 17L, 19L, 20L, 21L))
  expect_equal(model.matrix(ar_f), model.matrix(ar_n))
  expect_equal(get_structure(ar_f), get_structure(ar_n))

  ## splines
  sp_f <- build_sp(check_sp('splines', gap_fac, n.knots = c(2, 2)))
  sp_n <- build_sp(check_sp('splines', gap_num, n.knots = c(2, 2)))
  expect_equal(model.matrix(sp_f), model.matrix(sp_n))
  expect_equal(get_structure(sp_f), get_structure(sp_n))

  ## blocks: the coordinates kept with the effect are the labels
  bl_f <- build_sp(check_spatial(model = 'blocks', coordinates = gap_fac,
                                 id = rep(1:3, each = 6), var.ini = 1,
                                 response = 1:18))
  expect_identical(coordinates(bl_f), gap_num)
})

test_that("the competition model gets the neighbours and weights of the labels (#139)", {
  ped <- data.frame(self = 1:20, dad = c(0, 0, rep(1, 18)), mum = c(0, 0, rep(2, 18)))
  check_comp <- function(coord)
    check_genetic(model = 'competition', pedigree = ped, id = 3:20,
                  coordinates = coord, competition_decay = 1,
                  pec = list(present = FALSE), var.ini = diag(2),
                  response = seq_len(nrow(coord)))

  ## Gapped grid: no tree has a neighbour across the empty column x = 4.
  ## Neighbours per tree, written out: each side of the gap is a 3 x 3 block,
  ## whose corners have 3 neighbours, edges 5 and centre 8.
  nb <- competition_neighbours(check_comp(gap_fac)$coordinates, decay = 1)
  expect_identical(unname(rowSums(nb[, 9:16] != 0)),
                   c(3, 5, 3, 3, 5, 3, 5, 8, 5, 5, 8, 5, 3, 5, 3, 3, 5, 3))

  spec_f <- check_comp(gap_fac)
  spec_n <- check_comp(gap_num)
  inc <- function(s) model.matrix(additive_genetic_competition(
    pedigree = s$pedigree, coordinates = s$coordinates, id = s$id,
    decay = 1, autofill = TRUE))
  expect_equal(inc(spec_f), inc(spec_n))

  ## Full grid, x 3 apart and y 1 apart: an interior tree has neighbours at
  ## distances 3 (N, S: along x), 1 (E, W: along y) and sqrt(10) (diagonals);
  ## weights 1/d scaled so that their squares add up to one.
  aniso <- expand.grid(x = c(3, 6, 9), y = c(1, 2, 3))
  aniso_f <- data.frame(x = factor(aniso$x), y = factor(aniso$y))
  ped9 <- data.frame(self = 1:11, dad = c(0, 0, rep(1, 9)), mum = c(0, 0, rep(2, 9)))
  co <- check_genetic(model = 'competition', pedigree = ped9, id = 3:11,
                      coordinates = aniso_f, competition_decay = 1,
                      pec = list(present = FALSE), var.ini = diag(2),
                      response = 1:9)$coordinates
  nb <- competition_neighbours(co, decay = 1)
  centre <- which(aniso$x == 6 & aniso$y == 2)
  w <- 1 / sqrt(2 / 9 + 2 + 4 / 10)
  expect_equal(unname(nb[centre, 1:8]),
               w * c(1/3, 1/sqrt(10), 1, 1/sqrt(10), 1/3, 1/sqrt(10), 1, 1/sqrt(10)))
})

test_that("both callers refuse a coordinate that is not a number (#139)", {
  bad <- data.frame(x = factor(c('a', 'b', 'c')), y = c(1, 2, 3))
  expect_error(check_sp('AR', bad, rho = c(.5, .5)),
               "spatial component: column 'x' has values that are not numbers: 'a', 'b', 'c'",
               fixed = TRUE)
  ped <- data.frame(self = 1:5, dad = c(0, 0, 1, 1, 1), mum = c(0, 0, 2, 2, 2))
  expect_error(check_genetic(model = 'competition', pedigree = ped, id = 3:5,
                             coordinates = bad, competition_decay = 1,
                             pec = list(present = FALSE), var.ini = diag(2),
                             response = 1:3),
               "genetic component: column 'x' has values that are not numbers",
               fixed = TRUE)
})

test_that("a missing coordinate gives the same structure from a factor as from numbers (#139)", {
  na_num <- gap_num; na_num$x[6] <- NA
  na_fac <- gap_fac; na_fac$x[6] <- NA
  ar_f <- build_sp(check_sp('AR', na_fac, rho = c(.5, .5)))
  ar_n <- build_sp(check_sp('AR', na_num, rho = c(.5, .5)))
  expect_equal(model.matrix(ar_f), model.matrix(ar_n))
  expect_identical(sum(model.matrix(ar_f)[6, ]), 0)
})
