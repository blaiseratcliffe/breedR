context("Residuals against those of the neighbours")

## The weighted mean of the neighbours' values computed in another way: the
## neighbours of a tree are the trees within one spacing in each coordinate,
## and the weights come from the distances between the positions.
nb_by_distance <- function(coord, z, decay = 1, step = c(1, 1)) {
  x <- coord[[1]]
  y <- coord[[2]]
  mean.nb <- rep(NA_real_, length(z))
  n.nb <- rep(NA_integer_, length(z))
  for (i in seq_along(z)) {
    if (is.na(x[i]) || is.na(y[i])) next
    dx <- (x - x[i]) / step[1]
    dy <- (y - y[i]) / step[2]
    nb <- which(abs(dx) < 1.5 & abs(dy) < 1.5 & seq_along(z) != i & !is.na(z))
    w <- sqrt((x[nb] - x[i])^2 + (y[nb] - y[i])^2)^(-decay)
    n.nb[i] <- length(nb)
    if (length(nb)) mean.nb[i] <- sum(w * z[nb]) / sum(w)
  }
  list(neighbours = mean.nb, n = n.nb)
}

expect_pairs <- function(nr, coord, z, ...) {
  ref <- nb_by_distance(coord, z, ...)
  expect_equal(nr$pairs$neighbours, ref$neighbours, tolerance = 1e-13)
  expect_identical(nr$pairs$n, ref$n)
  expect_identical(nr$pairs$residual, as.vector(z))
  used <- !is.na(z) & !is.na(ref$neighbours)
  expect_identical(nr$n.pairs, sum(used))
  expect_equal(nr$cor, cor(z[used], ref$neighbours[used]), tolerance = 1e-13)
}

test_that("a 3 x 3 grid gives the means computed by hand", {
  ## Positions and values, row y = 1 first:
  ##    3 -1  4
  ##    1 -5  9
  ##    2 -6  5
  coord <- expand.grid(x = 1:3, y = 1:3)
  z <- c(3, -1, 4, 1, -5, 9, 2, -6, 5)

  ## decay = 2: weight 1 for the neighbours in the same row or column and 1/2
  ## for the diagonal ones
  hand <- c((-1 + 1 - 5 / 2) / 2.5,                 # (1, 1): 3 neighbours
            (3 + 4 - 5 + (1 + 9) / 2) / 4,          # (2, 1): 5
            (-1 + 9 - 5 / 2) / 2.5,                 # (3, 1): 3
            (3 + 2 - 5 + (-1 - 6) / 2) / 4,         # (1, 2): 5
            (-1 + 1 + 9 - 6 + (3 + 4 + 2 + 5) / 2) / 6,   # (2, 2): 8
            (4 + 5 - 5 + (-1 - 6) / 2) / 4,         # (3, 2): 5
            (1 - 6 - 5 / 2) / 2.5,                  # (1, 3): 3
            (2 + 5 - 5 + (1 + 9) / 2) / 4,          # (2, 3): 5
            (9 - 6 - 5 / 2) / 2.5)                  # (3, 3): 3
  expect_equal(hand, c(-1, 1.75, 2.2, -0.875, 10 / 6, 0.125, -3, 1.75, 0.2))

  nr <- neighbour_residuals(coord = coord, z = z, decay = 2)
  expect_s3_class(nr, 'breedR.neighbour_residuals')
  expect_equal(nr$pairs$neighbours, hand, tolerance = 1e-15)
  expect_identical(nr$pairs$n, c(3L, 5L, 3L, 5L, 8L, 5L, 3L, 5L, 3L))
  expect_identical(nr$pairs$residual, z)
  expect_identical(nr$n.pairs, 9L)
  expect_equal(nr$cor, cor(z, hand), tolerance = 1e-15)
  expect_identical(nr$decay, 2)

  ## decay = 1, the default: weights 1 and 1 / sqrt(2)
  s <- 1 / sqrt(2)
  hand1 <- c((-1 + 1 - 5 * s) / (2 + s),
             (3 + 4 - 5 + (1 + 9) * s) / (3 + 2 * s),
             (-1 + 9 - 5 * s) / (2 + s),
             (3 + 2 - 5 + (-1 - 6) * s) / (3 + 2 * s),
             (-1 + 1 + 9 - 6 + (3 + 4 + 2 + 5) * s) / (4 + 4 * s),
             (4 + 5 - 5 + (-1 - 6) * s) / (3 + 2 * s),
             (1 - 6 - 5 * s) / (2 + s),
             (2 + 5 - 5 + (1 + 9) * s) / (3 + 2 * s),
             (9 - 6 - 5 * s) / (2 + s))
  nr1 <- neighbour_residuals(coord = coord, z = z)
  expect_equal(nr1$pairs$neighbours, hand1, tolerance = 1e-15)
  expect_equal(nr1$cor, cor(z, hand1), tolerance = 1e-15)
  expect_identical(nr1$decay, 1)
})

test_that("the null mean and standard deviation follow their formulas", {
  coord <- expand.grid(x = 1:3, y = 1:3)
  z <- c(3, -1, 4, 1, -5, 9, 2, -6, 5)
  nr <- neighbour_residuals(coord = coord, z = z, decay = 2)

  ## Weights by hand: rows are trees, columns their neighbours
  W <- matrix(0, 9, 9)
  for (i in 1:9) for (j in 1:9) {
    d2 <- (coord$x[i] - coord$x[j])^2 + (coord$y[i] - coord$y[j])^2
    if (d2 == 1) W[i, j] <- 1
    if (d2 == 2) W[i, j] <- 1 / 2
  }
  W <- W / rowSums(W)
  M <- diag(9) - 1 / 9
  K <- M %*% (W + t(W)) %*% M / 2
  q <- sum(diag(t(W) %*% M %*% W))
  expect_equal(nr$null.mean, sum(diag(M %*% W)) / sqrt(8 * q), tolerance = 1e-14)
  expect_equal(nr$null.mean, -1 / sqrt(8 * q), tolerance = 1e-14)
  expect_equal(nr$null.sd, sqrt(2 * sum(diag(K %*% K)) / (8 * q)),
               tolerance = 1e-14)
  expect_equal(nr$statistic, (nr$cor - nr$null.mean) / nr$null.sd)
  expect_equal(nr$p.value, 2 * pnorm(-abs(nr$statistic)))
  ## The correlation written as the ratio of quadratic forms of the help page
  expect_equal(nr$cor,
               drop(z %*% M %*% W %*% z) /
                 sqrt(drop(z %*% M %*% z) * drop(z %*% t(W) %*% M %*% W %*% z)),
               tolerance = 1e-14)
})

test_that("trees at the border have the mean of the neighbours they have", {
  coord <- expand.grid(x = 1:6, y = 1:5)
  set.seed(150)
  z <- rnorm(30)
  nr <- neighbour_residuals(coord = coord, z = z)
  expect_pairs(nr, coord, z)

  corner <- coord$x %in% c(1, 6) & coord$y %in% c(1, 5)
  inside <- coord$x %in% 2:5 & coord$y %in% 2:4
  expect_identical(nr$pairs$n[corner], rep(3L, 4))
  expect_identical(nr$pairs$n[inside], rep(8L, 12))
  expect_identical(nr$pairs$n[!corner & !inside], rep(5L, 14))

  ## A mean: a constant added to the values is added to every mean, whatever
  ## the number of neighbours, and the correlation and its test do not change
  nr10 <- neighbour_residuals(coord = coord, z = z + 10)
  expect_equal(nr10$pairs$neighbours, nr$pairs$neighbours + 10,
               tolerance = 1e-13)
  expect_equal(nr10[c('cor', 'null.mean', 'null.sd', 'statistic', 'p.value')],
               nr[c('cor', 'null.mean', 'null.sd', 'statistic', 'p.value')],
               tolerance = 1e-12)
  ## The mean of the neighbours of the first corner
  expect_equal(nr$pairs$neighbours[1],
               (z[2] + z[7] + z[8] / sqrt(2)) / (2 + 1 / sqrt(2)),
               tolerance = 1e-15)
})

test_that("the order of the rows does not change the pairs of a tree", {
  coord <- expand.grid(x = 1:7, y = 1:6)
  set.seed(151)
  z <- rnorm(42)
  z[c(4, 20, 33)] <- NA
  nr <- neighbour_residuals(coord = coord, z = z)

  perm <- sample(42)
  nrp <- neighbour_residuals(coord = coord[perm, ], z = z[perm])
  expect_pairs(nrp, coord[perm, ], z[perm])
  expect_equal(nrp$pairs$neighbours, nr$pairs$neighbours[perm],
               tolerance = 1e-14)
  expect_identical(nrp$pairs$n, nr$pairs$n[perm])
  expect_identical(nrp$pairs$residual, nr$pairs$residual[perm])
  expect_equal(nrp$cor, nr$cor, tolerance = 1e-13)
  expect_equal(nrp$null.sd, nr$null.sd, tolerance = 1e-13)
  expect_equal(nrp$null.mean, nr$null.mean, tolerance = 1e-13)

  ## Values that tell the position: with z = 100 x + y, the mean of the eight
  ## neighbours of an inner tree is its own value
  zz <- 100 * coord$x + coord$y
  inner <- coord$x %in% 2:6 & coord$y %in% 2:5
  nrz <- neighbour_residuals(coord = coord[perm, ], z = zz[perm])
  expect_equal(nrz$pairs$neighbours[inner[perm]], zz[perm][inner[perm]],
               tolerance = 1e-12)
  expect_false(isTRUE(all.equal(nrz$pairs$neighbours[!inner[perm]],
                                zz[perm][!inner[perm]])))
})

test_that("missing values are left out of the means and keep their row", {
  coord <- expand.grid(x = 1:5, y = 1:5)
  set.seed(152)
  z <- rnorm(25)
  ## The tree at (1, 1) is missing, and so are all the neighbours of the tree
  ## at (5, 5): (4, 4), (5, 4) and (4, 5)
  miss <- c(1, 19, 20, 24)
  z[miss] <- NA
  nr <- neighbour_residuals(coord = coord, z = z)
  expect_pairs(nr, coord, z)
  expect_identical(nrow(nr$pairs), 25L)

  ## The missing tree has no residual but its neighbours have a mean
  expect_true(is.na(nr$pairs$residual[1]))
  expect_identical(nr$pairs$n[1], 3L)
  expect_false(is.na(nr$pairs$neighbours[1]))
  ## Its neighbour at (2, 1) has four neighbours left, with their weights
  ## scaled to add up to one
  expect_identical(nr$pairs$n[2], 4L)
  expect_equal(nr$pairs$neighbours[2],
               (z[3] + z[7] + (z[6] + z[8]) / sqrt(2)) / (2 + sqrt(2)),
               tolerance = 1e-15)
  ## The tree at (5, 5) has a residual and no neighbour with one
  expect_false(is.na(nr$pairs$residual[25]))
  expect_identical(nr$pairs$n[25], 0L)
  expect_true(is.na(nr$pairs$neighbours[25]))
  expect_identical(nr$n.pairs, 20L)

  ## The trees with a value are paired as if the others were not in the data
  ok <- !is.na(z)
  nr.ok <- neighbour_residuals(coord = coord[ok, ], z = z[ok])
  expect_equal(nr.ok$pairs$neighbours, nr$pairs$neighbours[ok],
               tolerance = 1e-14)
  expect_identical(nr.ok$pairs$n, nr$pairs$n[ok])
  expect_equal(nr.ok[c('cor', 'null.mean', 'null.sd', 'n.pairs')],
               nr[c('cor', 'null.mean', 'null.sd', 'n.pairs')],
               tolerance = 1e-13)
})

test_that("a record without coordinates has no neighbours and is nobody's", {
  coord <- expand.grid(x = 1:5, y = 1:4)
  set.seed(153)
  z <- rnorm(20)
  cna <- coord
  cna$x[7] <- NA           # the tree at (2, 2)
  cna[13, ] <- NA          # the tree at (3, 3)
  nr <- neighbour_residuals(coord = cna, z = z)
  expect_pairs(nr, cna, z)
  expect_true(all(is.na(nr$pairs$n[c(7, 13)])))
  expect_true(all(is.na(nr$pairs$neighbours[c(7, 13)])))
  expect_identical(nr$pairs$residual, z)
  ## the other trees: as if those two positions were empty
  nr.rm <- neighbour_residuals(coord = coord[-c(7, 13), ], z = z[-c(7, 13)])
  expect_equal(nr$pairs$neighbours[-c(7, 13)], nr.rm$pairs$neighbours,
               tolerance = 1e-14)
  expect_identical(nr$n.pairs, 18L)
})

test_that("holes, empty lines and unequal spacings give the right neighbours", {
  ## Columns 2 m apart, rows 3.5 m apart, starting away from zero, with an
  ## empty column and scattered holes, rows in random order
  set.seed(154)
  coord <- expand.grid(x = 10 + 2 * c(0:5, 7:11), y = -4 + 3.5 * (0:7))
  coord <- coord[sample(nrow(coord), 70), ]
  z <- rnorm(70)
  z[c(5, 40)] <- NA
  for (decay in c(1, 2, 0.5)) {
    nr <- neighbour_residuals(coord = coord, z = z, decay = decay)
    expect_pairs(nr, coord, z, decay = decay, step = c(2, 3.5))
  }
  ## The trees on either side of the empty column are not neighbours
  left <- which(coord$x == 20)
  expect_true(all(nr$pairs$n[left] <= 5L))

  ## A tree alone beyond an empty column, last in the data
  far <- rbind(expand.grid(x = 1:6, y = 1:6), data.frame(x = 8, y = 1))
  zf <- rnorm(37)
  nrf <- neighbour_residuals(coord = far, z = zf)
  expect_pairs(nrf, far, zf)
  expect_identical(nrf$pairs$n[37], 0L)
  expect_identical(nrf$n.pairs, 36L)
})

test_that("the weights are those of the competition model, scaled to a mean", {
  set.seed(155)
  coord <- expand.grid(x = 1:6, y = 3 * (1:5))[sample(30, 26), ]
  z <- rnorm(26)
  for (decay in c(1, 2)) {
    B <- as.matrix(competition(coordinates = coord,
                               covariance = Matrix::Diagonal(26),
                               decay = decay)$incidence.matrix)
    expect_equal(rowSums(B^2), rep(1, 26))
    nr <- neighbour_residuals(coord = coord, z = z, decay = decay)
    expect_equal(nr$pairs$neighbours, drop(B %*% z) / rowSums(B),
                 tolerance = 1e-14)
    expect_identical(nr$pairs$n, unname(as.integer(rowSums(B > 0))))
  }
})

## A fit of a model with an intercept only, made by hand: its residuals are the
## responses minus the given estimates. 'data' is found by build.mf().
fit_by_hand <- function(data, fixed, intercept) {
  mf <- build.mf(call('remlf90', fixed = fixed, data = quote(data)))
  estimate <- function(v) data.frame(value = v, s.e. = 1, row.names = '1')
  structure(
    list(mf = mf,
         effects = build.effects(mf, NULL, NULL, NULL, NULL),
         components = list(pedigree = FALSE),
         fixed = list(Intercept = lapply(intercept, estimate))),
    class = c('breedR', 'remlf90'))
}

test_that("the residuals and the coordinates of a fit are used by position", {
  ## A stored fit of globulus with a splines spatial effect
  res <- load_res('spl')
  coord <- globulus[, c('x', 'y')]
  e <- residuals(res)
  expect_identical(length(e), nrow(globulus))
  expect_equal(unname(as.matrix(coordinates(res))), unname(as.matrix(coord)))
  nr <- neighbour_residuals(res)
  expect_pairs(nr, coord, unname(e), step = c(3, 3))
  expect_identical(rownames(nr$pairs), names(e))
  expect_identical(nrow(nr$pairs), nrow(globulus))
  expect_equal(nr, neighbour_residuals(coord = coord, z = e))

  ## A fit without a spatial effect has no coordinates
  res0 <- load_res('fixonly')
  expect_error(neighbour_residuals(res0), 'has no coordinates')
  nr0 <- neighbour_residuals(res0, coord = coord)
  expect_pairs(nr0, coord, unname(residuals(res0)), step = c(3, 3))
  coordinates(res0) <- coord
  expect_equal(neighbour_residuals(res0), nr0)

  ## Other values of the same records
  expect_equal(neighbour_residuals(res, z = globulus$phe_X)$pairs$neighbours,
               nb_by_distance(coord, globulus$phe_X, step = c(3, 3))$neighbours,
               tolerance = 1e-13)
})

test_that("row names of the data other than 1..n do not move the pairs", {
  ## A subset of a data frame, in another order and with a missing response:
  ## its row names are not its row numbers
  set.seed(156)
  full <- data.frame(expand.grid(x = 1:5, y = 1:5), phe = rnorm(25))
  d <- full[sample(25, 20), ]
  d$phe[3] <- NA
  fit <- fit_by_hand(d, phe ~ 1, 0.25)
  e <- residuals(fit)
  expect_equal(unname(e), d$phe - 0.25)
  expect_identical(names(e), rownames(d))
  expect_false(identical(names(e), as.character(1:20)))
  ## fitted() names the same records by position (#198)
  expect_identical(names(fitted(fit)), as.character(1:20))

  nr <- neighbour_residuals(fit, coord = d[, c('x', 'y')])
  expect_pairs(nr, d[, c('x', 'y')], unname(e))
  expect_identical(rownames(nr$pairs), rownames(d))
  expect_true(is.na(nr$pairs$residual[3]))
  expect_identical(nr$n.pairs, sum(!is.na(nr$pairs$residual) &
                                     !is.na(nr$pairs$neighbours)))

  ## The same with the coordinates assigned to the fit
  coordinates(fit) <- d[, c('x', 'y')]
  expect_equal(neighbour_residuals(fit), nr)

  ## The same trees in the order of the grid: each tree keeps its pair
  o <- order(d$y, d$x)
  fit.o <- fit_by_hand(d[o, ], phe ~ 1, 0.25)
  nr.o <- neighbour_residuals(fit.o, coord = d[o, c('x', 'y')])
  expect_identical(rownames(nr.o$pairs), rownames(d)[o])
  expect_equal(nr.o$pairs[rownames(d), ], nr$pairs, tolerance = 1e-14)
  expect_equal(nr.o$cor, nr$cor, tolerance = 1e-13)
})

test_that("a multi-trait fit is refused and takes the residuals of one trait", {
  set.seed(160)
  d <- data.frame(expand.grid(x = 1:5, y = 1:4), h = rnorm(20), d = rnorm(20))
  d$d[c(2, 11)] <- NA
  fit <- fit_by_hand(d, cbind(h, d) ~ 1, c(h = 0.5, d = -1))
  e <- residuals(fit)
  expect_identical(dim(e), c(20L, 2L))
  coord <- d[, c('x', 'y')]
  expect_error(neighbour_residuals(fit, coord = coord), 'multi-trait model')
  expect_error(neighbour_residuals(fit, coord = coord, z = e),
               "'z' must be a numeric vector")
  for (trait in c('h', 'd')) {
    nr <- neighbour_residuals(fit, coord = coord, z = e[, trait])
    expect_pairs(nr, coord, unname(d[[trait]] - c(h = 0.5, d = -1)[[trait]]))
    expect_identical(rownames(nr$pairs), rownames(d))
  }
  ## A one-column matrix is one trait
  expect_equal(neighbour_residuals(coord = coord, z = e[, 'd', drop = FALSE]),
               neighbour_residuals(coord = coord, z = e[, 'd']))
})

test_that("inputs that cannot be paired are refused", {
  coord <- expand.grid(x = 1:6, y = 1:6)
  set.seed(157)
  z <- rnorm(36)
  expect_error(neighbour_residuals(coord = coord), 'both arguments coord and z')
  expect_error(neighbour_residuals(z = z), 'both arguments coord and z')
  expect_error(neighbour_residuals(list(), coord = coord, z = z),
               'fitted with breedR')
  for (bad in list(0, -1, c(1, 2), NA_real_, 'a', Inf))
    expect_error(neighbour_residuals(coord = coord, z = z, decay = bad),
                 "'decay' must be a positive number")

  ## One value for each row of coordinates: no recycling, no truncation
  expect_error(neighbour_residuals(coord = coord, z = z[-36]),
               '35 values and 36 rows of coordinates')
  expect_error(neighbour_residuals(coord = coord, z = c(z, z)),
               '72 values and 36 rows of coordinates')
  expect_error(neighbour_residuals(coord = coord, z = z[1:6]),
               '6 values and 36 rows of coordinates')
  expect_error(neighbour_residuals(coord = coord[-1, ], z = z),
               '36 values and 35 rows of coordinates')
  expect_error(neighbour_residuals(coord = coord, z = as.character(z)),
               "'z' must be a numeric vector")
  expect_error(neighbour_residuals(coord = cbind(coord, 1), z = z),
               'two numeric columns')
  expect_error(neighbour_residuals(coord = data.frame(x = letters[1:6],
                                                      y = rep(1:6, each = 6)),
                                   z = z),
               'two numeric columns')

  ## Two records at one position
  dup <- coord
  dup[5, ] <- dup[6, ]
  expect_error(neighbour_residuals(coord = dup, z = z),
               'More than one record at the same position')

  ## A line, or two
  expect_error(neighbour_residuals(coord = data.frame(x = 1:36, y = 1), z = z),
               'at least three rows and three columns')
  expect_error(neighbour_residuals(coord = expand.grid(x = 1:18, y = 1:2),
                                   z = z),
               'at least three rows and three columns')

  ## Fewer than three pairs
  z3 <- rep(NA_real_, 36)
  z3[c(1, 2, 36)] <- 1:3
  expect_error(neighbour_residuals(coord = coord, z = z3),
               'Fewer than three records')
})

test_that("positions off the grid are refused, not given other neighbours", {
  ## A position half a step off its line passes the check of regular spacing
  ## on a grid of this size and halves the spacing of the grid that is built
  g <- expand.grid(x = 1:30, y = 1:5)
  set.seed(158)
  z <- rnorm(150)
  expect_error(neighbour_residuals(coord = g, z = z), NA)
  g1 <- g
  g1$x[5] <- 5.5
  expect_identical(unname(build_grid(g1)$step), c(0.5, 1))
  expect_error(neighbour_residuals(coord = g1, z = z),
               'not a whole number of spacings')
  ## beyond the last line
  g2 <- g
  g2$x[30] <- 30.5
  expect_error(neighbour_residuals(coord = g2, z = z),
               'not a whole number of spacings')
  ## a gap of one spacing and a half
  g3 <- expand.grid(x = 1:10, y = 1:10)
  g3$x[g3$x >= 6] <- g3$x[g3$x >= 6] + 0.5
  expect_error(neighbour_residuals(coord = g3, z = rnorm(100)),
               'not a whole number of spacings')
  ## A spacing that is not a round number is not taken for one
  g4 <- expand.grid(x = 0.3 + 0.7 * (0:11), y = 0.1 * (1:9))
  z4 <- rnorm(108)
  expect_pairs(neighbour_residuals(coord = g4, z = z4), g4, z4,
               step = c(0.7, 0.1))
})

test_that("print and plot methods show the result", {
  coord <- expand.grid(x = 1:6, y = 1:5)
  set.seed(159)
  z <- rnorm(30)
  z[4] <- NA
  nr <- neighbour_residuals(coord = coord, z = z)
  out <- capture.output(res <- print(nr))
  expect_identical(res, nr)
  expect_true(any(grepl('Records with both values: 29 of 30', out, fixed = TRUE)))
  expect_true(any(grepl(paste('Correlation:', format(nr$cor, digits = 3)), out,
                        fixed = TRUE)))
  expect_true(any(grepl('p-value', out, fixed = TRUE)))

  p <- plot(nr)
  expect_s3_class(p, 'ggplot')
  expect_identical(nrow(p$data), 29L)
  expect_equal(p$data$residual, z[-4])
  expect_equal(p$data$neighbours, nr$pairs$neighbours[-4])
  expect_error(ggplot2::ggplot_build(p), NA)
})
