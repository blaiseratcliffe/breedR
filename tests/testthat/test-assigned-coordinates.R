### Coordinates assigned to a fit: one row for each record (#346) ###
context("Coordinates assigned to a fit (#346)")

g <- expand.grid(x = 1:6, y = 1:6)
set.seed(346)
d <- data.frame(y1 = 10 + rnorm(36), y2 = 5 + rnorm(36),
                group = factor(rep(1:3, 12)))
u <- c(-1, 0, 1)

## A fit made by hand on the records of g, without the backend: for each trait
## a mean and an effect of three groups. The fitted values of y1 are 10 + u.
hand_fit <- function(response, data = d) {
  mf <- build.mf(call('remlf90', fixed = as.formula(paste(response, '~ 1')),
                      random = ~ group, data = quote(data)))
  nt <- NCOL(model.response(mf))
  est <- function(value) data.frame(value = value, s.e. = 1)
  structure(
    list(mf = mf,
         effects = build.effects(mf, NULL, NULL, NULL, list(group = diag(nt))),
         components = list(pedigree = FALSE, spatial = FALSE),
         fixed = list(Intercept = lapply(c(y1 = 10, y2 = 5)[seq_len(nt)], est)),
         ranef = list(group = lapply(seq_len(nt), function(j) est(u)))),
    class = c('breedR', 'remlf90'))
}
assigned <- function(fit, value) {
  coordinates(fit) <- value
  fit
}
xy_of <- function(x) unname(as.matrix(x[, 1:2]))
counts <- function(rows, records)
  paste0('The coordinates must have one row for each record of the fit, in ',
         'the same order: there are ', rows, ' rows and ', records, ' records.')

## Records 3 and 20 without a location: the first lacks x, the second both
lost <- c(3, 20)
g.na <- g
g.na$x[lost] <- NA
g.na$y[20] <- NA

test_that("another number of rows than records is an error, with both counts (#346)", {
  fit <- hand_fit('y1')
  value <- list(g[-1, ], g[1:18, ], g[1, ], rbind(g, g + 6), rbind(g, c(7, 1)))
  for (v in value) {
    ## 18 and 1 divide 36, and 36 divides 72: plot() recycled these
    expect_error(assigned(fit, v), counts(nrow(v), 36), fixed = TRUE)
    expect_error(assigned(fit, as.matrix(v)), counts(nrow(v), 36), fixed = TRUE)
    expect_error(assigned(fit, sp::SpatialPoints(v)), counts(nrow(v), 36),
                 fixed = TRUE)
  }
  ## a fit without coordinates has none to give
  expect_error(suppressMessages(assigned(fit, fit)), counts(0, 36), fixed = TRUE)
  ## the fit is left as it was, and takes the right rows
  f <- fit
  expect_error(coordinates(f) <- g[-1, ], counts(35, 36), fixed = TRUE)
  expect_true(identical(f, fit))
  coordinates(f) <- g
  expect_equal(xy_of(coordinates(f)), xy_of(g))
})

test_that("a multi-trait fit and one with missing phenotypes need one row for each record (#346)", {
  dn <- d
  dn$y1[c(3, 20)] <- NA
  fits <- list(hand_fit('cbind(y1, y2)'), hand_fit('y1', dn),
               hand_fit('cbind(y1, y2)', dn))
  for (fit in fits) {
    expect_equal(xy_of(coordinates(assigned(fit, g))), xy_of(g))
    ## one row for each value, or for each record with a phenotype
    expect_error(assigned(fit, rbind(g, g)), counts(72, 36), fixed = TRUE)
    expect_error(assigned(fit, g[-c(3, 20), ]), counts(34, 36), fixed = TRUE)
  }
  ## a stored fit of two traits
  mt <- load_res('mt')
  s3 <- douglas[douglas$site == 's3', c('x', 'y')]
  n <- nrow(s3)
  expect_equal(dim(model.response(mt$mf)), c(n, 2))
  expect_error(assigned(mt, s3[-1, ]), counts(n - 1, n), fixed = TRUE)
  expect_error(assigned(mt, rbind(s3, s3)), counts(2 * n, n), fixed = TRUE)
  expect_equal(xy_of(coordinates(assigned(mt, s3))), xy_of(s3))
})

test_that("each record is drawn at the position of its row (#346)", {
  o <- c(8, 36:9, 1:7)          # not the order of the grid
  go <- g[o, ]
  fit <- hand_fit('y1', d[o, ])
  drawn <- function(fit, type) {
    p <- plot(fit, type)$data
    p[order(p$x, p$y), ]
  }
  own <- cbind(g, z = d$y1, u = u[d$group])[order(g$x, g$y), ]
  for (v in list(go, as.matrix(go), as.list(go), sp::SpatialPoints(go))) {
    f <- assigned(fit, v)
    p <- drawn(f, 'phenotype')
    expect_equal(xy_of(p), xy_of(own))
    expect_equal(unname(p$z), own$z)
    expect_equal(unname(drawn(f, 'residuals')$z), own$z - 10 - own$u)
  }
  ## the rows are matched by position: this check notices another order
  expect_false(isTRUE(all.equal(unname(drawn(assigned(fit, g), 'phenotype')$z),
                                own$z)))
})

test_that("NA is stored for a record without a location (#346)", {
  fit <- hand_fit('y1')
  ints <- as.matrix(g)
  storage.mode(ints) <- 'integer'
  values <- list(g, setNames(g, c('row', 'col')), `rownames<-`(g, 101:136),
                 as.matrix(g), unname(as.matrix(g)), ints)
  na <- unname(is.na(g.na))
  for (v in values) {
    ## as the same value without NA is stored, but for the NA
    stored <- as.data.frame(sp::coordinates(v))
    stored[na] <- NA
    v[na] <- NA
    expect_silent(f <- assigned(fit, v))
    expect_identical(coordinates(f), stored)
    ## one row for each record all the same
    expect_error(assigned(fit, v[-1, ]), counts(35, 36), fixed = TRUE)
    expect_error(assigned(fit, rbind(v, v)), counts(72, 36), fixed = TRUE)
  }
  ## NaN is a missing value too, as in the coordinates of a spatial effect
  f <- assigned(fit, replace(g, cbind(5, 1), NaN))
  expect_identical(which(is.na(coordinates(f)$x)), 5L)
  ## nothing else changes in the fit
  f <- assigned(fit, g.na)
  f$coordinates <- NULL
  expect_true(identical(f, fit))
})

test_that("a value in which no record has a location is an error (#346)", {
  none <- paste('No record has a location: every row of the coordinates has',
                'a missing value.')
  fit <- hand_fit('y1')
  mixed <- g                    # x is missing for some and y for the others
  mixed$x[1:10] <- NA
  mixed$y[11:36] <- NA
  ## two empty columns of a file are logical
  empty <- read.csv(text = c('id,x,y', paste0(1:36, ',,')))[, c('x', 'y')]
  expect_true(all(vapply(empty, is.logical, NA)))
  value <- list(both = transform(g, x = NA_real_, y = NA_real_),
                x = transform(g, x = NA), y = transform(g, y = NA_real_),
                mixed = mixed, empty = empty)
  for (start in list(fit, assigned(fit, g))) for (v in value) {
    for (w in list(v, as.matrix(v))) {
      f <- start
      expect_error(coordinates(f) <- w, none, fixed = TRUE)
      expect_true(identical(f, start))
    }
    ## a wrong number of rows is told first
    expect_error(assigned(start, v[-1, ]), counts(35, 36), fixed = TRUE)
    ## one record with a location is enough
    v[7, ] <- g[7, ]
    expect_silent(f <- assigned(start, v))
    expect_equal(which(stats::complete.cases(coordinates(f))), 7)
  }
  ## a fit with coordinates of its own takes none, whatever they are
  for (key in c('ar', 'mtcp')) {
    fit <- load_res(key)
    own <- coordinates(fit)
    for (v in list(replace(own, 1, NA), replace(own, 1:2, NA),
                   matrix(NA, nrow(own), 2))) {
      expect_message(f <- assigned(fit, v), 'already has coordinates')
      expect_true(identical(f, fit))
    }
  }
})

test_that("what sp::coordinates() refuses stays refused, also beside NA (#346)", {
  fit <- hand_fit('y1')
  ## the first condition: a warning before the error would be returned
  told <- function(value)
    tryCatch({assigned(fit, value); 'accepted'}, condition = conditionMessage)
  for (v in list(g, g.na)) {
    for (inf in c(Inf, -Inf)) {
      expect_identical(told(replace(v, cbind(7, 1), inf)),
                       'non-finite coordinates')
      expect_identical(told(replace(as.matrix(v), cbind(7, 1), inf)),
                       'non-finite coordinates')
    }
    no.number <- 'cannot derive coordinates from non-numeric matrix'
    expect_identical(told(transform(v, x = factor(x))), no.number)
    expect_identical(told(transform(v, y = as.character(y))), no.number)
    m <- as.matrix(v)
    storage.mode(m) <- 'character'
    expect_identical(told(m), no.number)
    expect_identical(told(as.matrix(v) > 3), no.number)
    expect_match(told(v$x), 'unable to find an inherited method')
  }
  expect_match(told(NULL), 'unable to find an inherited method')
  ## NA is for a data frame or a matrix
  expect_identical(told(as.list(g.na)), 'NA values in coordinates')
})

test_that("records without a location are not drawn, and the others are at their places (#346)", {
  fit <- hand_fit('y1')
  value <- list(phenotype = d$y1, fitted = 10 + u[d$group],
                residuals = d$y1 - 10 - u[d$group])
  z <- rev(d$y2)
  at <- paste(g$x, g$y)
  ## whether the values drawn at the positions of the located records are theirs
  in_place <- function(p, own) {
    p <- p$data[stats::complete.cases(p$data[, c('x', 'y')]), ]
    k <- match(paste(p$x, p$y), at)
    setequal(k, setdiff(1:36, lost)) && !anyDuplicated(k) &&
      isTRUE(all.equal(unname(p$z), unname(own[k])))
  }
  for (v in list(g.na, as.matrix(g.na))) {
    f <- assigned(fit, v)
    for (type in names(value)) {
      expect_true(in_place(plot(f, type), value[[type]]))
      ## the check notices values at other places
      expect_false(in_place(plot(f, type), value[[type]][c(2:36, 1)]))
    }
    expect_true(in_place(plot(f, z = z), z))
    expect_false(in_place(plot(f, z = z[c(2:36, 1)]), z))
  }
})

test_that("variogram() and neighbour_residuals() take the NA of an assignment as those of coord (#346)", {
  fit <- hand_fit('y1')
  f <- assigned(fit, g.na)
  e <- d$y1 - 10 - u[d$group]
  vg <- function(...) variogram(..., plot = 'none')
  expect_message(v <- vg(f), '^2 observations were left out of the variogram')
  expect_identical(v, suppressMessages(vg(fit, coord = g.na)))
  expect_equal(v, vg(coord = g[-lost, ], z = e[-lost]))
  nr <- neighbour_residuals(f)
  expect_identical(nr, neighbour_residuals(fit, coord = g.na))
  expect_equal(nr$cor, neighbour_residuals(coord = g[-lost, ], z = e[-lost])$cor)
  expect_equal(which(is.na(nr$pairs$n)), lost)
})

test_that("the coordinates of a spatial or a competition effect stay (#346)", {
  for (key in c('ar', 'blk', 'spl', 'mtcp')) {
    fit <- load_res(key)
    own <- coordinates(fit)
    for (v in list(own, own[rev(seq_len(nrow(own))), ], own[1:10, ],
                   replace(own, cbind(1, 1), NA))) {
      expect_message(f <- assigned(fit, v), 'already has coordinates')
      expect_true(identical(f, fit))
    }
  }
})

test_that("coordinates that were assigned can be assigned again (#346)", {
  fit <- hand_fit('y1')
  right <- assigned(fit, g)
  expect_silent(f <- assigned(assigned(fit, g[36:1, ]), g))
  expect_true(identical(f, right))
  expect_silent(f <- assigned(right, g))
  expect_true(identical(f, right))
  ## with and without NA
  expect_true(identical(assigned(right, g.na), assigned(fit, g.na)))
  expect_true(identical(assigned(assigned(fit, g.na), g), right))
  ## another number of rows is refused, and those of before are kept
  f <- right
  expect_error(coordinates(f) <- g[1:18, ], counts(18, 36), fixed = TRUE)
  expect_true(identical(f, right))
  ## a fit with the wrong number of rows, as earlier versions stored them
  old <- fit
  old$coordinates <- g[1:18, ]
  expect_error(assigned(old, g[-1, ]), counts(35, 36), fixed = TRUE)
  expect_true(identical(assigned(old, g), right))
})
