### The full grid of a splines effect has the lines of the fit's own grid: with
### autofill = FALSE the observed lines only, with autofill = TRUE also the
### empty lines between them (#256). No binaries needed.

## Cubic B-splines at the positions x, by the recursion of Cox and de Boor,
## one column per basis function
cox_de_boor <- function(x, k, ord = 4) {
  B <- outer(x, seq_len(length(k) - 1), function(x, j) k[j] <= x & x < k[j + 1])
  B <- B + 0
  for (m in seq_len(ord)[-1]) {
    j <- seq_len(length(k) - m)
    B <- vapply(j, function(j)
      (x - k[j]) / (k[j + m - 1] - k[j]) * B[, j] +
      (k[j + m] - x) / (k[j + m] - k[j + 1]) * B[, j + 1], numeric(length(x)))
  }
  B
}

## The tensor product at each position, the second coordinate varying fastest
tensor <- function(at, knots) {
  Bx <- cox_de_boor(at$x, knots[[1]])
  By <- cox_de_boor(at$y, knots[[2]])
  t(vapply(seq_len(nrow(at)), function(i) c(outer(By[i, ], Bx[i, ])),
           numeric(ncol(Bx) * ncol(By))))
}

expect_full_grid <- function(effect, x, y) {
  mm <- model.matrix(effect, fullgrid = TRUE)
  at <- expand.grid(x = x, y = y)
  expect_equal(attr(mm, 'coordinates'), at, check.attributes = FALSE)
  expect_equal(dim(mm), c(nrow(at), ncol(effect$incidence.matrix)))
  if (nrow(mm) == nrow(at))
    expect_equal(unname(as.matrix(mm)), tensor(at, effect$knots),
                 check.attributes = FALSE)
}

## Trials of ten columns: two empty rows, an empty row and column, a tree
## between two rows, and rows without a regular spacing
gap     <- expand.grid(x = c(1:15, 18:30), y = 1:10)
gap_xy  <- expand.grid(x = c(1:4, 6:12), y = c(1:7, 9:12))
stray   <- expand.grid(x = 1:30, y = 1:10)
stray$x[7] <- 5.5
xs      <- c(0, 1, 3, 4, 7, 9, 10, 14, 15, 17)
uneven  <- expand.grid(x = xs, y = 1:10)

test_that("with autofill = FALSE the full grid has the observed lines only (#256)", {
  expect_full_grid(breedr_splines(gap, autofill = FALSE), c(1:15, 18:30), 1:10)
  expect_full_grid(breedr_splines(gap_xy, autofill = FALSE),
                   c(1:4, 6:12), c(1:7, 9:12))
})

test_that("with autofill = FALSE the full grid takes a position off the grid (#256)", {
  expect_full_grid(breedr_splines(stray, autofill = FALSE),
                   c(1:5, 5.5, 6:30), 1:10)
})

test_that("with autofill = FALSE the full grid takes rows without a regular spacing (#256)", {
  expect_full_grid(breedr_splines(uneven, autofill = FALSE), xs, 1:10)
})

test_that("a record without coordinates adds no line to the full grid (#256)", {
  d <- rbind(gap, data.frame(x = NA, y = NA))
  expect_full_grid(breedr_splines(d, autofill = FALSE), c(1:15, 18:30), 1:10)
  expect_full_grid(breedr_splines(d), 1:30, 1:10)
})

test_that("with autofill = TRUE, the default, the empty lines are filled", {
  expect_full_grid(breedr_splines(gap), 1:30, 1:10)
  expect_full_grid(breedr_splines(gap, autofill = TRUE), 1:30, 1:10)
  expect_full_grid(breedr_splines(gap_xy), 1:12, 1:12)
})

test_that("the full grid of a stored fit is that of its trial", {
  expect_full_grid(load_res('spl')$effects$spatial$effects[[1]],
                   3 * (0:31), 3 * (0:35))
})

test_that("plot(fit, 'fullspatial') draws the lines of the fit's grid (#256)", {
  ## The stored fit, with its solutions, on a trial of other coordinates
  drawn <- function(coord, autofill) {
    fit <- load_res('spl')
    sp  <- breedr_splines(coord, n.knots = c(2, 2), autofill = autofill)
    b   <- c(ranef(fit)$spatial)
    stopifnot(length(b) == ncol(sp$incidence.matrix))
    fit$effects$spatial$effects[[1]] <- sp
    list(data = plot(fit, 'fullspatial')$data, b = b, knots = sp$knots)
  }
  expect_drawn <- function(p, x, y) {
    at <- expand.grid(x = x, y = y)
    expect_equal(p$data[c('x', 'y')], at, check.attributes = FALSE)
    expect_equal(p$data$z, drop(tensor(at, p$knots) %*% p$b),
                 check.attributes = FALSE)
  }
  expect_drawn(drawn(gap, FALSE), c(1:15, 18:30), 1:10)
  expect_drawn(drawn(gap, TRUE), 1:30, 1:10)
  expect_drawn(drawn(stray, FALSE), c(1:5, 5.5, 6:30), 1:10)
})
