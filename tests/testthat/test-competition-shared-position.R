#### Context: one individual per position in the competition model (#191) ####
context("One individual per position in the competition model")

## A full 3 x 3 grid with unit spacing, one record per tree. Trees 1 to 9 are
## founders coded 1 to 9 in record order, so their codes, the columns of the
## competition incidence and the record numbers coincide. Tree 10 has no
## position of its own: it is used to put a second tree on a used position.
grid3 <- data.frame(x = rep(1:3, times = 3), y = rep(1:3, each = 3))
ped10 <- build_pedigree(1:3, data = data.frame(self = 1:10, sire = 0, dam = 0))

## Neighbours of each tree with decay 1, worked out by hand: weight 1 for a
## neighbour in the same row or column, 1/sqrt(2) for a diagonal one, scaled
## so that the squares add up to one. A corner has 2 + 1 neighbours, a side
## 3 + 2 and the centre 4 + 4.
orth <- list(c(2, 4), c(1, 3, 5), c(2, 6), c(1, 5, 7), c(2, 4, 6, 8),
             c(3, 5, 9), c(4, 8), c(5, 7, 9), c(6, 8))
diag_nb <- list(5, c(4, 6), 5, c(2, 8), c(1, 3, 7, 9), c(2, 8), 5, c(4, 6), 5)
W_hand <- matrix(0, 9, 10)
for (i in 1:9) {
  k <- sqrt(length(orth[[i]]) + length(diag_nb[[i]]) / 2)
  W_hand[i, orth[[i]]] <- 1 / k
  W_hand[i, diag_nb[[i]]] <- 1 / sqrt(2) / k
}

spec <- function(id, coord, pec = FALSE)
  check_genetic(model = 'competition', pedigree = ped10, id = id,
                coordinates = coord, competition_decay = 1, pec = pec,
                var.ini = diag(2), response = as.matrix(seq_along(id)))
comp_incidence <- function(s)
  as.matrix(model.matrix(additive_genetic_competition(
    s$pedigree, s$coordinates, s$id, s$competition_decay, s$autofill)))

test_that("the fixture is what the hand-written neighbours assume", {
  expect_null(attr(ped10, 'map'))
  expect_equal(unname(rowSums(W_hand^2)), rep(1, 9))
  expect_equal(W_hand[5, c(2, 1)], c(1 / sqrt(6), 1 / sqrt(12)))
})

test_that("two trees at one position are refused, naming their rows, in either order (#191)", {
  ## tree 10 at the centre, after tree 5
  co <- rbind(grid3, grid3[5, ])
  expect_error(spec(1:10, co), 'records of different individuals share a position')
  expect_error(spec(1:10, co), '(rows 5, 10 of coord)', fixed = TRUE)
  ## tree 10 at the centre, before tree 5
  expect_error(spec(c(10, 1:9), rbind(grid3[5, ], grid3)),
               '(rows 1, 6 of coord)', fixed = TRUE)
  ## the same with pec
  expect_error(spec(1:10, co, pec = list(present = TRUE, var.ini = 1)),
               '(rows 5, 10 of coord)', fixed = TRUE)
})

test_that("remlf90() and gibbsf90() refuse two trees at one position before building the model (#191)", {
  dat <- data.frame(rbind(grid3, grid3[5, ]), self = 1:10,
                    phe = c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1, -0.9, 2.0, 0.6, -0.2))
  gen <- list(model = 'competition', pedigree = ped10, id = 'self',
              coord = dat[, c('x', 'y')], competition_decay = 1,
              pec = list(present = FALSE))
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        build.effects = function(...) stop('model built'),
                        .package = "breedR")
  expect_error(remlf90(phe ~ 1, genetic = gen, data = dat, method = 'em'),
               '(rows 5, 10 of coord)', fixed = TRUE)
  ## gibbsf90() looks for its binary before anything else
  bin <- tempfile('fake_bin_'); dir.create(bin)
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  expect_error(gibbsf90(phe ~ 1, genetic = gen, data = dat, n_samples = 10,
                        breedR.bin = bin),
               '(rows 5, 10 of coord)', fixed = TRUE)
  ## one tree per position reaches the model
  dat1 <- dat[1:9, ]
  gen$coord <- dat1[, c('x', 'y')]
  expect_error(remlf90(phe ~ 1, genetic = gen, data = dat1, method = 'em'),
               'model built')
})

test_that("one tree per position gives the hand-built competition incidence", {
  s <- spec(1:9, grid3)
  expect_equal(unname(comp_incidence(s)), W_hand)
  ## and in another record order, with the rows in that order
  o <- c(9, 4, 1, 7, 2, 8, 5, 3, 6)
  expect_equal(unname(comp_incidence(spec(o, grid3[o, ]))), W_hand[o, ])
})

test_that("repeated records of one tree at its position are accepted, whatever their order (#191)", {
  ## second records of trees 1 and 5, after or before all first records
  co <- rbind(grid3, grid3[c(1, 5), ])
  expect_equal(unname(comp_incidence(spec(c(1:9, 1, 5), co))),
               W_hand[c(1:9, 1, 5), ])
  expect_equal(unname(comp_incidence(spec(c(1, 5, 1:9), co[c(10, 11, 1:9), ]))),
               W_hand[c(1, 5, 1:9), ])
})

test_that("records without a complete position are left to the check of missing coordinates", {
  ## two trees with no position at all, as the founders the simulator
  ## returns, are not two trees sharing a position
  co <- rbind(grid3, data.frame(x = c(NA, NA), y = c(NA, NA)))
  ped11 <- build_pedigree(1:3, data = data.frame(self = 1:11, sire = 0, dam = 0))
  expect_error(check_genetic(model = 'competition', pedigree = ped11, id = 1:11,
                             coordinates = co, competition_decay = 1, pec = FALSE,
                             var.ini = diag(2), response = as.matrix(c(1:9, NA, NA))),
               NA)
})
