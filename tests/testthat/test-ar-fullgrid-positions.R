### The full grid of an AR effect has its lines where the trial has them: with
### autofill = FALSE the lines of the observations, evenly spaced or not, with
### autofill = TRUE also the empty lines between them (#320). No binaries needed.

ar <- function(coord, autofill = FALSE)
  breedr_ar(coord, rho = c(.5, .5), autofill = autofill)

## The cell of each record in a grid with lines at x and y, x varying fastest
cell_of <- function(d, x, y) match(d[[1]], x) + length(x) * (match(d[[2]], y) - 1)

## The full grid has the lines x and y, one column per level of the effect, and
## the level of each record at the coordinates of the record
expect_full_grid <- function(effect, d, x, y) {
  mm <- model.matrix(effect, fullgrid = TRUE)
  at <- attr(mm, 'coordinates')
  expect_equal(at, expand.grid(x, y), check.attributes = FALSE)
  expect_identical(names(at), names(d))
  expect_equal(unname(as.matrix(mm)) + 0, diag(length(x) * length(y)))
  rec <- which(!is.na(d[[1]]))
  level <- max.col(as.matrix(model.matrix(effect))[rec, ])
  expect_equal(level, cell_of(d[rec, ], x, y))
  expect_equal(at[level, ], d[rec, ], check.attributes = FALSE)
}

## Trials with two empty rows, with empty columns, with both, with a tree
## between two rows, and with rows without a regular spacing
gap_x  <- expand.grid(x = c(1:15, 18:30), y = 1:10)
gap_y  <- expand.grid(x = 1:10, y = c(1:7, 9:12, 15:20))
gap_xy <- expand.grid(x = c(1:4, 6:12), y = c(1:7, 9:14))
stray  <- expand.grid(x = 1:30, y = 1:10)
stray$x[7] <- 5.5
xs     <- c(0, 1, 3, 4, 7, 9, 10, 14, 15, 17)
uneven <- expand.grid(x = xs, y = 1:10)
even   <- expand.grid(x = 3 * (1:12), y = 2 * (1:9))

test_that("with autofill = FALSE the full grid has the lines of the trial: empty rows or columns (#320)", {
  expect_full_grid(ar(gap_x), gap_x, c(1:15, 18:30), 1:10)
  expect_full_grid(ar(gap_y), gap_y, 1:10, c(1:7, 9:12, 15:20))
  expect_full_grid(ar(gap_xy), gap_xy, c(1:4, 6:12), c(1:7, 9:14))
})

test_that("with autofill = FALSE the full grid has the lines of the trial: a position off the grid, rows without a regular spacing (#320)", {
  expect_full_grid(ar(stray), stray, c(1:5, 5.5, 6:30), 1:10)
  expect_full_grid(ar(uneven), uneven, xs, 1:10)
})

test_that("a record without coordinates, the order of the records and the names of the coordinates do not matter (#320)", {
  set.seed(320)
  d <- rbind(gap_x, data.frame(x = NA, y = NA))[sample(281), ]
  names(d) <- c('row', 'column')
  expect_full_grid(ar(d), d, c(1:15, 18:30), 1:10)
})

test_that("evenly spaced lines and filled lines are where they were", {
  expect_full_grid(ar(even), even, 3 * (1:12), 2 * (1:9))
  expect_full_grid(ar(even, TRUE), even, 3 * (1:12), 2 * (1:9))
  expect_full_grid(ar(gap_x, TRUE), gap_x, 1:30, 1:10)
  expect_full_grid(ar(gap_xy, TRUE), gap_xy, 1:12, 1:14)
})

test_that("the full grid reads autofill as the fit did, also where it is not a logical (#320)", {
  for (autofill in list(0, 0L, 'FALSE', 'F')) {
    expect_full_grid(ar(gap_x, autofill), gap_x, c(1:15, 18:30), 1:10)
    expect_full_grid(ar(stray, autofill), stray, c(1:5, 5.5, 6:30), 1:10)
  }
  ## if() reads the code of a factor, so that the fit fills the empty lines
  for (autofill in list(1, 'TRUE', factor('FALSE')))
    expect_full_grid(ar(gap_x, autofill), gap_x, 1:30, 1:10)
})

test_that("a grid that does not say autofill is taken as evenly spaced", {
  effect <- ar(gap_x, TRUE)
  attr(effect, 'grid')$autofill <- NULL
  expect_full_grid(effect, gap_x, 1:30, 1:10)
})

test_that("the full grids of splines and blocks effects are those of their trial", {
  at <- function(effect) attr(model.matrix(effect, fullgrid = TRUE), 'coordinates')
  expect_equal(at(breedr_splines(gap_x, autofill = FALSE)),
               expand.grid(x = c(1:15, 18:30), y = 1:10), check.attributes = FALSE)
  expect_equal(at(breedr_splines(gap_x)), expand.grid(x = 1:30, y = 1:10),
               check.attributes = FALSE)
  for (autofill in c(FALSE, TRUE))
    expect_equal(at(breedr_blocks(gap_x, id = gap_x$y, autofill = autofill)), gap_x,
                 check.attributes = FALSE)
})

## The stored fit, with its solutions for 32 by 36 lines, on a trial of other
## coordinates. Some trees are missing, none of the lines
xl <- c(1:10, 13:30, 30.5, 31:33)
yl <- c(1:20, 22:37)
trial <- expand.grid(x = xl, y = yl)[-c(5, 100, 700), ]
stored <- function(effect) {
  fit <- load_res('ar')
  fit$effects$spatial$effects[[1]] <- effect
  fit
}
expect_drawn <- function(fit, d, x, y) {
  p <- plot(fit, 'fullspatial')$data
  b <- fit$ranef$spatial[[1]]$value
  expect_length(b, length(x) * length(y))
  expect_equal(p[c('x', 'y')], expand.grid(x = x, y = y), check.attributes = FALSE)
  expect_equal(p$z, b)
  rec <- match(paste(d$x, d$y), paste(p$x, p$y))
  expect_equal(p$z[rec], b[cell_of(d, x, y)])
}

test_that("plot(fit, 'fullspatial') draws the value of each record at its position (#320)", {
  expect_drawn(stored(ar(trial)), trial, xl, yl)
})

test_that("a fit saved by an earlier version is drawn at the positions of its records (#320)", {
  ## what the effect stored up to this change: no positions of the lines
  effect <- ar(trial)
  attr(effect, 'grid') <- attr(effect, 'grid')[
    c('origin', 'step', 'length', 'idx', 'regular', 'autofill')]
  expect_drawn(stored(effect), trial, xl, yl)
  ## and a stored fit with autofill = TRUE, as it is
  expect_drawn(load_res('ar'), data.frame(x = as.numeric(globulus$x),
                                          y = as.numeric(globulus$y)),
               3 * (0:31), 3 * (0:35))
})
