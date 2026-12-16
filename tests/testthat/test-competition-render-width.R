#### Context: width of the rendered competition blocks (#207) ####
context("Width of the rendered competition blocks")

## A 3 x 3 grid with its centre missing: eight trees, none with more than
## four neighbours, so the neighbours of a tree used to fill fewer columns than
## the 8 + 8 that the parameter file declares. Trees 1 to 8 are founders coded
## 1 to 8 in record order, so their pedigree codes, the columns of the pec
## incidence matrix and the record numbers all coincide.
ring <- data.frame(x = c(1, 2, 3, 1, 3, 1, 2, 3),
                   y = c(1, 1, 1, 2, 2, 3, 3, 3))
ped_ring <- build_pedigree(1:3, data = data.frame(self = 1:8, sire = 0, dam = 0))

## Neighbours of each tree by code, and their weights with decay 1 and unit
## spacing, worked out by hand: an orthogonal neighbour at distance 1 and a
## diagonal one at sqrt(2), scaled so that the squares add up to one. A corner
## has two orthogonal neighbours (1/sqrt(2) each); a side has two orthogonal
## (1/sqrt(3)) and two diagonal ones (1/sqrt(6)).
s2 <- 1/sqrt(2); s3 <- 1/sqrt(3); s6 <- 1/sqrt(6)
ring_nb <- list(c(2, 4), c(1, 3, 4, 5), c(2, 5), c(1, 2, 6, 7),
                c(2, 3, 7, 8), c(4, 7), c(4, 5, 6, 8), c(5, 7))
ring_wt <- list(c(s2, s2), c(s3, s3, s6, s6), c(s2, s2), c(s3, s6, s3, s6),
                c(s6, s3, s6, s3), c(s2, s2), c(s6, s6, s3, s3), c(s2, s2))
pad8 <- function(v) c(v, rep(0, 8 - length(v)))
## weight k of a tree in column k, the code of that neighbour in column 8 + k
ring_expected <- t(mapply(function(w, j) c(pad8(w), pad8(j)), ring_wt, ring_nb))

test_that("the fixture is what the hand-written neighbours assume", {
  expect_null(attr(ped_ring, 'map'))
  expect_equal(max(lengths(ring_nb)), 4)
})

test_that("a layout with no tree of 8 neighbours renders 8 + 8 columns (#207)", {
  gc <- additive_genetic_competition(ped_ring, ring, id = 1:8, decay = 1)
  pec <- permanent_environmental_competition(ring, decay = 1)
  for (r in list(renderpf90(gc), renderpf90(pec))) {
    expect_identical(r$pos, 1:8)
    expect_identical(r$nest, 9:16)
    expect_equal(unname(r$data), ring_expected)
  }
})

test_that("in a fitted model, weight k and neighbour k of each block are read together (#207)", {
  ## A spatial effect of blocks follows the competition blocks in the data
  data <- data.frame(ring, self = 1:8, y = c(1.2, 0.3, -0.4, 2.1, 0.8, -1.5, 0.6, 1.1),
                     bl = factor(c(1, 1, 2, 1, 2, 3, 3, 3)))
  gen <- check_genetic(model = 'competition', pedigree = ped_ring, id = 1:8,
                       coordinates = ring, competition_decay = 1,
                       pec = list(present = TRUE, var.ini = 1),
                       var.ini = diag(2), response = data$y)
  ## do.call(): check_spatial() evaluates the call of its id argument
  sp <- do.call(check_spatial, list(model = "blocks", coordinates = ring,
                                    id = data$bl, var.ini = 1,
                                    response = data$y))
  mc <- call('remlf90', fixed = y ~ 1, genetic = gen, spatial = sp,
             data = quote(data))
  mf <- build.mf(mc)
  eff <- build.effects(mf, genetic = gen, spatial = sp, generic = NULL,
                       var.ini = list(residuals = 1))
  pf90 <- progsf90(mf, NULL, eff, res.var.ini = 1)
  ef <- pf90$parameter$effects
  col <- function(x) as.integer(strsplit(x, ' ')[[1]][1])
  pos <- function(nm) vapply(ef[[nm]], function(x) col(x), 1L)
  nest <- function(nm) vapply(ef[[nm]], function(x)
    as.integer(strsplit(x, ' ')[[1]][4]), 1L)

  ## the effect after the competition blocks reads its own column, and no
  ## weight or neighbour of either block is read from it or past it
  sp_col <- col(ef$spatial)
  expect_equal(unname(pf90$data[, sp_col]), c(1, 1, 2, 1, 2, 3, 3, 3))
  expect_identical(ncol(pf90$data), sp_col)
  expect_true(all(c(pos("genetic"), nest("genetic")[-1], pos("pec"), nest("pec")) < sp_col))

  ## direct genetic effect: the code of the tree itself
  expect_equal(unname(pf90$data[, pos('genetic')[1]]), 1:8)
  ## genetic competition (the other 8 lines of the group) and pec
  for (nm in c('genetic', 'pec')) {
    k <- if (nm == 'genetic') 2:9 else 1:8
    expect_equal(unname(pf90$data[, pos(nm)[k]]), ring_expected[, 1:8],
                 label = paste(nm, 'weights'))
    expect_equal(unname(pf90$data[, nest(nm)[k]]), ring_expected[, 8 + 1:8],
                 label = paste(nm, 'neighbours'))
  }
})

test_that("a group renders its members' data unchanged where they are not narrow", {
  coord <- as.matrix(expand.grid(x = 1:3, y = 1:3))   # the centre has 8 neighbours
  block <- factor(rep(1:3, 3))
  ped <- build_pedigree(1:3, data = data.frame(self = 1:9, sire = 0, dam = 0))
  models <- list(
    diagonal = diagonal(block),
    blocks = breedr_blocks(coord, id = block),
    ar = breedr_ar(coord, rho = c(.3, .4)),
    splines = breedr_splines(coord, n.knots = c(2, 2)),
    animal = additive_genetic_animal(pedigree = ped, idx = 1:9),
    generic = generic(incidence = cbind(rep(1:3, 3), 3:1), covariance = diag(2)),
    competition = additive_genetic_competition(pedigree = ped,
                    coordinates = coord, id = 1:9, decay = 1),
    pec = permanent_environmental_competition(coordinates = coord, decay = 1))
  for (nm in names(models)) {
    mm <- renderpf90.matrix(model.matrix(models[[nm]]))
    expect_equal(renderpf90(effect_group(list(models[[nm]]), 1, 1))$data, mm,
                 label = nm)
  }
  expect_identical(ncol(renderpf90.matrix(model.matrix(models$competition))), 16L)
})

test_that("renderpf90.matrix() keeps the values at a given width", {
  ## at most one non-zero value per row, all of them 1, as when every tree
  ## has a single neighbour: the indicator form would drop the weights
  m <- Matrix::sparseMatrix(i = 1:3, j = c(2, 1, 2), x = 1, dims = c(3, 2))
  expect_identical(ncol(renderpf90.matrix(m)), 1L)
  expect_equal(renderpf90.matrix(m, width = 8),
               cbind(1, matrix(0, 3, 7), c(2, 1, 2), matrix(0, 3, 7)))
  expect_error(renderpf90.matrix(Matrix::sparseMatrix(i = c(1, 1), j = 1:2,
                                                      x = 1, dims = c(1, 2)),
                                 width = 1), 'at most 1')
})
