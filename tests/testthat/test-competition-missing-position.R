#### Context: records without a position in the competition model (#179) ####
context("Records without a position in the competition model")

## A full 3 x 3 grid with unit spacing, one record per tree. Trees 1 to 9 are
## founders coded 1 to 9; tree 10 is the record without a position. Its row
## is inserted first, in the middle or last.
grid3 <- data.frame(x = rep(1:3, times = 3), y = rep(1:3, each = 3))
ped10 <- build_pedigree(1:3, data = data.frame(self = 1:10, sire = 0, dam = 0))

## Neighbours of each tree with decay 1, worked out by hand: weight 1 for a
## neighbour in the same row or column, 1/sqrt(2) for a diagonal one, scaled
## so that the squares add up to one.
orth <- list(c(2, 4), c(1, 3, 5), c(2, 6), c(1, 5, 7), c(2, 4, 6, 8),
             c(3, 5, 9), c(4, 8), c(5, 7, 9), c(6, 8))
diag_nb <- list(5, c(4, 6), 5, c(2, 8), c(1, 3, 7, 9), c(2, 8), 5, c(4, 6), 5)
W_hand <- matrix(0, 9, 9)
for (i in 1:9) {
  k <- sqrt(length(orth[[i]]) + length(diag_nb[[i]]) / 2)
  W_hand[i, orth[[i]]] <- 1 / k
  W_hand[i, diag_nb[[i]]] <- 1 / sqrt(2) / k
}

## The records with the one without a position (tree 10) at row k: the
## records are trees `ids`, and the hand-written incidence with an empty row
## and column inserted at k
at <- function(k, nopos = data.frame(x = NA_real_, y = NA_real_)) {
  o <- append(1:9, 10, after = k - 1)
  list(coord = rbind(grid3, nopos)[o, ], ids = o, k = k,
       W = rbind(cbind(W_hand, 0), 0)[o, o])
}
dmat <- function(x) unname(as.matrix(x))

spec <- function(id, coord, response, pec = FALSE, var.ini = diag(2))
  check_genetic(model = 'competition', pedigree = ped10, id = id,
                coordinates = coord, competition_decay = 1, pec = pec,
                var.ini = var.ini, response = response)

test_that("the fixture is what the hand-written neighbours assume", {
  expect_null(attr(ped10, 'map'))
  expect_equal(rowSums(W_hand^2), rep(1, 9))
  expect_equal(at(10)$W[1:9, 1:9], W_hand)
})

test_that("a record without coordinates has no neighbours and is nobody's neighbour, first, in the middle or last (#179)", {
  for (k in c(1, 5, 10)) {
    a <- at(k)
    comp <- competition(a$coord, covariance = Matrix::Diagonal(10), decay = 1)
    expect_equal(dmat(model.matrix(comp)), a$W)
    pec <- permanent_environmental_competition(a$coord, decay = 1)
    expect_equal(dmat(model.matrix(pec)), a$W)
    ## columns are individuals: tree i is column i
    gc <- additive_genetic_competition(ped10, a$coord, id = a$ids, decay = 1)
    expect_equal(dmat(model.matrix(gc))[, a$ids], a$W)
  }
  ## called directly, a row with one coordinate has no position either: its
  ## coordinate, here off the grid, does not shape the grid of the others
  for (nopos in list(data.frame(x = NA_real_, y = 50),
                     data.frame(x = 2.5, y = NA_real_))) {
    a <- at(5, nopos)
    comp <- competition(a$coord, covariance = Matrix::Diagonal(10), decay = 1)
    expect_equal(dmat(model.matrix(comp)), a$W)
  }
})

test_that("a record without a phenotype or coordinates is accepted (#179)", {
  for (k in c(1, 5, 10)) {
    a <- at(k)
    y <- replace(seq_len(10) / 10, k, NA)
    expect_error(spec(a$ids, a$coord, y), NA)
    ## multi-trait: no trait observed
    y2 <- cbind(y, rev(y)); y2[k, ] <- NA
    expect_error(spec(a$ids, a$coord, y2, var.ini = diag(4),
                      pec = list(present = TRUE, var.ini = diag(2))), NA)
  }
})

test_that("a record with a phenotype and a missing coordinate, or with one coordinate missing, is refused naming its rows (#179)", {
  a <- at(5)
  msg <- 'each record needs both coordinates, or neither if it has no phenotype'
  y <- seq_len(10)
  y_na <- replace(y, 5, NA)
  ## a phenotype and no coordinates
  expect_error(spec(a$ids, a$coord, y), msg)
  expect_error(spec(a$ids, a$coord, y), '(rows 5 of coord)', fixed = TRUE)
  ## one coordinate missing, x or y, with or without a phenotype
  co_x <- a$coord; co_x$y[5] <- 2
  co_y <- a$coord; co_y$x[5] <- 2
  for (co in list(co_x, co_y)) for (resp in list(y, y_na))
    expect_error(spec(a$ids, co, resp), '(rows 5 of coord)', fixed = TRUE)
  ## both kinds together, in row order
  co <- a$coord[c(1:9, 10), ]; co$x[2] <- NA
  expect_error(spec(a$ids, co, replace(y, 2, NA)), '(rows 2, 5 of coord)',
               fixed = TRUE)
  ## multi-trait: one trait observed is a phenotype
  y2 <- cbind(y, y); y2[5, 1] <- NA
  expect_error(spec(a$ids, a$coord, y2, var.ini = diag(4),
                    pec = list(present = TRUE, var.ini = diag(2))),
               '(rows 5 of coord)', fixed = TRUE)
  ## more than ten rows
  ped30 <- build_pedigree(1:3, data = data.frame(self = 1:30, sire = 0, dam = 0))
  co <- rbind(grid3, data.frame(x = rep(NA_real_, 21), y = NA_real_))
  expect_error(check_genetic(model = 'competition', pedigree = ped30, id = 1:30,
                             coordinates = co, competition_decay = 1, pec = FALSE,
                             var.ini = diag(2), response = seq_len(30)),
               '(rows 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, ... of coord)', fixed = TRUE)
})

test_that("a record without a phenotype at a known position keeps its neighbours", {
  y <- replace(seq_len(9) / 10, 5, NA)
  s <- spec(1:9, grid3, y)
  gc <- additive_genetic_competition(s$pedigree, s$coordinates, s$id, decay = 1)
  expect_equal(dmat(model.matrix(gc))[, 1:9], W_hand)
})

## remlf90() and gibbsf90() stop before the backend: the parameter and data
## files are taken as they would be written
captured <- new.env()
fake_bin <- function() {
  bin <- tempfile('fake_bin_'); dir.create(bin)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  bin
}

test_that("remlf90() and gibbsf90() refuse a record with a phenotype and no position, or with one coordinate (#179)", {
  a <- at(5)
  dat <- data.frame(a$coord, self = a$ids, phe = seq_len(10) / 10)
  gen <- list(model = 'competition', pedigree = ped10, id = 'self',
              coord = dat[, c('x', 'y')], competition_decay = 1,
              pec = list(present = FALSE))
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        build.effects = function(...) stop('model built'),
                        .package = "breedR")
  expect_error(remlf90(phe ~ 1, genetic = gen, data = dat, method = 'em'),
               '(rows 5 of coord)', fixed = TRUE)
  bin <- fake_bin(); on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  expect_error(gibbsf90(phe ~ 1, genetic = gen, data = dat, n_samples = 10,
                        breedR.bin = bin),
               '(rows 5 of coord)', fixed = TRUE)
  ## one coordinate missing and no phenotype
  dat$x[5] <- 2; dat$phe[5] <- NA
  gen$coord <- dat[, c('x', 'y')]
  expect_error(remlf90(phe ~ 1, genetic = gen, data = dat, method = 'em'),
               '(rows 5 of coord)', fixed = TRUE)
  expect_error(gibbsf90(phe ~ 1, genetic = gen, data = dat, n_samples = 10,
                        breedR.bin = bin),
               '(rows 5 of coord)', fixed = TRUE)
})

test_that("breedR.sample.phenotype() output fits as returned through remlf90() and gibbsf90() (#179)", {
  S <- matrix(c(2, -1, -1, 2), 2, 2)
  set.seed(8)
  sim <- breedR.sample.phenotype(fixed = c(mu = 10),
    genetic = list(model = 'competition', Nparents = c(10, 10), sigma2_a = S,
                   check.factorial = FALSE, competition_decay = 1, pec = 0.5),
    spatial = list(model = 'AR', grid.size = c(10, 10), rho = c(.5, .5),
                   sigma2_s = 1),
    residual.variance = 1)
  fo <- is.na(sim$sire) & is.na(sim$dam)
  ## the founders come first, without coordinates nor phenotype
  expect_identical(which(fo), 1:20)
  expect_true(all(is.na(sim[fo, c('Var1', 'Var2', 'phenotype')])))
  expect_false(anyNA(sim[!fo, c('Var1', 'Var2', 'phenotype')]))

  gen <- function(d) list(model = 'competition', pedigree = sim[, 1:3],
                          id = 'self', coord = d[, c('Var1', 'Var2')],
                          competition_decay = 1,
                          pec = list(present = TRUE, var.ini = 0.5))
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        write.progsf90 = function(pf90, dir) {
                          captured$pf90 <- pf90; stop('files written')
                        }, .package = "breedR")
  ## weights then neighbours of an effect's competition lines, as in
  ## test-competition-render-width.R
  rendered <- function(fit) {
    expect_error(fit, 'files written')
    p <- captured$pf90; rm('pf90', envir = captured)
    ef <- p$parameter$effects
    fld <- function(x, i) as.integer(strsplit(x, ' ')[[1]][i])
    block <- function(nm, k) p$data[, c(vapply(ef[[nm]][k], fld, 1L, 1),
                                        vapply(ef[[nm]][k], fld, 1L, 4))]
    list(gc = block('genetic', 2:9), pec = block('pec', 1:8))
  }
  bin <- fake_bin(); on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  for (fitter in c('remlf90', 'gibbsf90')) {
    run <- function(d) if (fitter == 'remlf90')
      remlf90(phenotype ~ 1, genetic = gen(d), data = d, method = 'em')
      else gibbsf90(phenotype ~ 1, genetic = gen(d), data = d, n_samples = 10,
                    breedR.bin = bin)
    r <- rendered(run(sim))
    r0 <- rendered(run(sim[!fo, ]))
    ## the founders have no neighbours
    expect_true(all(r$gc[fo, ] == 0))
    expect_true(all(r$pec[fo, ] == 0))
    ## every other tree has the neighbours and weights it has without them:
    ## individuals keep their codes, records move down by the 20 founders
    expect_equal(unname(r$gc[!fo, ]), unname(r0$gc))
    shift <- cbind(matrix(0, 100, 8), ifelse(r0$pec[, 9:16] > 0, 20, 0))
    expect_equal(unname(r$pec[!fo, ]), unname(r0$pec + shift))
  }
})
