#### Context: a competition model whose last record has no neighbour (#208) ####
context("Competition model with a tree without neighbours as the last record")

## Six trees on a 3 x 3 grid with unit spacing: an L of five trees and a sixth
## at (3, 3), whose three neighbouring positions (2, 2), (2, 3) and (3, 2) are
## empty. That tree is the last record. Trees 1 to 6 are founders coded 1 to 6
## in record order, so their codes, the columns of the competition incidence
## and the record numbers coincide.
tiny <- data.frame(x = c(1, 2, 3, 1, 1, 3), y = c(1, 1, 1, 2, 3, 3))
ped6 <- build_pedigree(1:3, data = data.frame(self = 1:6, sire = 0, dam = 0))

## Neighbours of each tree with decay 1, worked out by hand: weight 1 for a
## neighbour in the same row or column, 1/sqrt(2) for a diagonal one, scaled
## so that the squares add up to one.
##   tree 1 (1,1): 2 and 4 in line               -> 1/sqrt(2) each
##   tree 2 (2,1): 1 and 3 in line, 4 diagonal   -> 1/sqrt(2.5), 1/sqrt(5)
##   tree 3 (3,1): 2 in line                     -> 1
##   tree 4 (1,2): 1 and 5 in line, 2 diagonal   -> 1/sqrt(2.5), 1/sqrt(5)
##   tree 5 (1,3): 4 in line                     -> 1
##   tree 6 (3,3): none                          -> an empty row and column
W_tiny <- matrix(0, 6, 6)
W_tiny[1, c(2, 4)] <- 1 / sqrt(2)
W_tiny[2, c(1, 3)] <- 1 / sqrt(2.5); W_tiny[2, 4] <- 1 / sqrt(5)
W_tiny[3, 2] <- 1
W_tiny[4, c(1, 5)] <- 1 / sqrt(2.5); W_tiny[4, 2] <- 1 / sqrt(5)
W_tiny[5, 4] <- 1

## The layout of the issue: a 6 x 6 block and a 37th tree two columns away
## from it, last in the data. In `first` the same records come with that tree
## first, an order whose competition model could already be built.
big <- rbind(expand.grid(x = 1:6, y = 1:6), data.frame(x = 8, y = 1))
nb <- nrow(big)
first <- c(nb, seq_len(nb - 1))
back <- order(first)   # row k of the data in `first` order is record first[k]

dmat <- function(x) unname(as.matrix(x))

test_that("the fixtures are what the hand-written neighbours assume", {
  expect_null(attr(ped6, 'map'))
  expect_equal(rowSums(W_tiny^2), c(1, 1, 1, 1, 1, 0))
  ## the last record has no neighbour and is nobody's neighbour
  nbt <- competition_neighbours(tiny, decay = 1)
  expect_true(all(nbt[6, ] == 0))
  expect_false(any(nbt[, 8 + 1:8] == 6))
  nbb <- competition_neighbours(big, decay = 1)
  expect_true(all(nbb[nb, ] == 0))
  expect_false(any(nbb[, 8 + 1:8] == nb))
})

test_that("competition() builds the hand-written incidence when the last tree has no neighbour (#208)", {
  comp <- competition(tiny, covariance = Matrix::Diagonal(6), decay = 1)
  expect_equal(dim(model.matrix(comp)), c(6L, 6L))
  expect_equal(dmat(model.matrix(comp)), W_tiny)
  ## the same trees with the isolated one first, which main already built
  o <- c(6, 1:5)
  comp_o <- competition(tiny[o, ], covariance = Matrix::Diagonal(6), decay = 1)
  expect_equal(dmat(model.matrix(comp_o)), W_tiny[o, o])
})

test_that("both competition effects equal those of the same records in another order (#208)", {
  ## columns are records: map back rows and columns
  comp <- competition(big, covariance = Matrix::Diagonal(nb), decay = 1)
  comp_f <- competition(big[first, ], covariance = Matrix::Diagonal(nb), decay = 1)
  expect_equal(dim(model.matrix(comp)), c(nb, nb))
  expect_equal(dmat(model.matrix(comp)), dmat(model.matrix(comp_f))[back, back])

  pec <- permanent_environmental_competition(big, decay = 1)
  pec_f <- permanent_environmental_competition(big[first, ], decay = 1)
  expect_equal(dim(model.matrix(pec)), c(nb, nb))
  expect_equal(dmat(model.matrix(pec)), dmat(model.matrix(pec_f))[back, back])
  expect_true(all(dmat(model.matrix(pec))[nb, ] == 0))
  expect_true(all(dmat(model.matrix(pec))[, nb] == 0))

  ## columns are individuals of the pedigree: map back rows only
  pedb <- build_pedigree(1:3, data = data.frame(self = 1:nb, sire = 0, dam = 0))
  gc <- additive_genetic_competition(pedb, big, id = 1:nb, decay = 1)
  gc_f <- additive_genetic_competition(pedb, big[first, ], id = first, decay = 1)
  expect_equal(dim(model.matrix(gc)), c(nb, nb))
  expect_equal(dmat(model.matrix(gc)), dmat(model.matrix(gc_f))[back, ])
})

test_that("the genetic competition effect gives the hand-written incidence by individual (#208)", {
  ## founders coded 11 to 16 in record order, plus founders 1 to 10 never
  ## observed: the incidence has a column per individual of the pedigree
  ped16 <- build_pedigree(1:3, data = data.frame(self = 1:16, sire = 0, dam = 0))
  gc <- additive_genetic_competition(ped16, tiny, id = 11:16, decay = 1)
  expected <- cbind(matrix(0, 6, 10), W_tiny)
  expect_equal(dmat(model.matrix(gc)), expected)
})

test_that("remlf90() and gibbsf90() build the competition model when the last tree has no neighbour (#208)", {
  dat <- data.frame(tiny, self = 1:6, phe = c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1))
  gen <- list(model = 'competition', pedigree = ped6, id = 'self',
              coord = dat[, c('x', 'y')], competition_decay = 1,
              pec = list(present = TRUE, var.ini = 1))
  ## the incidences of both competition effects in the captured model; NULL
  ## when the model was never built, so that the comparison fails only once
  incidences <- function(effects) {
    if (is.null(effects)) return(NULL)
    list(genetic = dmat(model.matrix(effects$genetic$effects$genetic_competition)),
         pec = dmat(model.matrix(effects$pec$effects$pec)))
  }
  built <- NULL
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        progsf90 = function(mf, weights, effects, ...) {
                          built <<- effects
                          stop('model built')
                        },
                        .package = "breedR")
  expect_error(remlf90(phe ~ 1, genetic = gen, data = dat, method = 'em'),
               'model built')
  expect_equal(incidences(built), list(genetic = W_tiny, pec = W_tiny))

  ## gibbsf90() looks for its binary before anything else
  bin <- tempfile('fake_bin_'); dir.create(bin)
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  built <- NULL
  expect_error(gibbsf90(phe ~ 1, genetic = gen, data = dat, n_samples = 10,
                        breedR.bin = bin),
               'model built')
  expect_equal(incidences(built), list(genetic = W_tiny, pec = W_tiny))
})

test_that("matrix.short16() has a column per record when the last record has no neighbour (#208)", {
  ## three records: 1 and 2 are each other's neighbour, 3 has none
  M <- matrix(0, 3, 16)
  M[1, c(1, 9)] <- c(1, 2)    # record 1: weight 1 on record 2
  M[2, c(5, 13)] <- c(1, 1)   # record 2: weight 1 on record 1
  expected <- matrix(c(0, 1, 0,
                       1, 0, 0,
                       0, 0, 0), 3, 3)
  expect_equal(dmat(matrix.short16(M)), expected)
})
