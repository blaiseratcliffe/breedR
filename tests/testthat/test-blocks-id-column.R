#### Context: the id of a blocks model given as a column of data (#126) ####
context("The id of a blocks model given as a column name in data")

## Six records on a 3 x 2 grid. The blocks of each record are written out by
## hand below, so the incidence matrix is checked against them, not against
## check_spatial() or breedr_blocks()
set.seed(126)
coord <- expand.grid(x = 1:3, y = 1:2)

blocks_of <- function(column) {
  dat <- data.frame(y = rnorm(6))
  dat$b <- column
  spec <- check_spatial(model = 'blocks', coordinates = coord, id = 'b',
                        data = dat, response = dat$y)
  ## as build.effects() does (R/progsf90.R:106-107)
  sp <- do.call('breedr_blocks', spec)
  list(id = spec$id, Z = as.matrix(model.matrix(sp)))
}

## Incidence matrix of record -> block, written by hand
incidence <- function(blocks, labels) {
  Z <- matrix(0, length(blocks), length(labels),
              dimnames = list(NULL, labels))
  Z[cbind(seq_along(blocks), match(blocks, labels))] <- 1
  Z
}

test_that("decimal block codes are as many blocks as distinct values", {
  ## replicate.block coding: 1.1 and 1.2 are different blocks
  res <- blocks_of(c(1.1, 1.2, 2.1, 1.1, 2.1, 1.2))
  expect_identical(levels(res$id), c('1.1', '1.2', '2.1'))
  expect_equal(res$Z,
               rbind(c(1, 0, 0),
                     c(0, 1, 0),
                     c(0, 0, 1),
                     c(1, 0, 0),
                     c(0, 0, 1),
                     c(0, 1, 0)),
               check.attributes = FALSE)
  expect_identical(colnames(res$Z), c('1.1', '1.2', '2.1'))
})

test_that("character block labels are kept", {
  res <- blocks_of(c('B1', 'B10', 'B2', 'B10', 'B1', 'B2'))
  expect_identical(levels(res$id), c('B1', 'B10', 'B2'))
  expect_equal(res$Z,
               rbind(c(1, 0, 0),
                     c(0, 1, 0),
                     c(0, 0, 1),
                     c(0, 1, 0),
                     c(1, 0, 0),
                     c(0, 0, 1)),
               check.attributes = FALSE)
  expect_identical(colnames(res$Z), c('B1', 'B10', 'B2'))
})

test_that("a factor keeps its labels, also numbers in character order", {
  ## levels "1" "10" "2": the records of block 10 stay in block 10
  res <- blocks_of(factor(c('1', '2', '10', '10', '2', '1')))
  expect_identical(levels(res$id), c('1', '10', '2'))
  expect_identical(colnames(res$Z), c('1', '10', '2'))
  expect_equal(res$Z[, '10'], c(0, 0, 1, 1, 0, 0))
  expect_equal(res$Z[, '2'],  c(0, 1, 0, 0, 1, 0))
  expect_equal(res$Z[, '1'],  c(1, 0, 0, 0, 0, 1))
})

test_that("unused levels of a factor column are dropped", {
  res <- blocks_of(factor(c('a', 'c', 'a', 'c', 'c', 'a'),
                          levels = c('a', 'b', 'c')))
  expect_identical(levels(res$id), c('a', 'c'))
  expect_equal(res$Z,
               incidence(c('a', 'c', 'a', 'c', 'c', 'a'), c('a', 'c')))
})

test_that("an integer column gives the same blocks as before", {
  res <- blocks_of(c(3L, 1L, 2L, 10L, 1L, 3L))
  expect_identical(levels(res$id), c('1', '2', '3', '10'))
  expect_equal(res$Z,
               rbind(c(0, 0, 1, 0),
                     c(1, 0, 0, 0),
                     c(0, 1, 0, 0),
                     c(0, 0, 0, 1),
                     c(1, 0, 0, 0),
                     c(0, 0, 1, 0)),
               check.attributes = FALSE)
  expect_identical(colnames(res$Z), c('1', '2', '3', '10'))
})

test_that("a missing block id leaves its record out of every block", {
  res <- blocks_of(c('B1', NA, 'B2', 'B1', 'B2', 'B2'))
  expect_identical(levels(res$id), c('B1', 'B2'))
  expect_equal(unname(res$Z[2, ]), c(0, 0))
})

test_that("a double column of whole codes keeps their integer spelling", {
  ## as.character(1e5) is "1e+05"; the labels stay as they were read before
  b <- c(1e5, 2e5, NA, 3e6, 2e5, 1e5)
  res <- blocks_of(b)
  expect_identical(levels(res$id), c('100000', '200000', '3000000'))
  expect_equal(res$Z,
               rbind(c(1, 0, 0),
                     c(0, 1, 0),
                     c(0, 0, 0),
                     c(0, 0, 1),
                     c(0, 1, 0),
                     c(1, 0, 0)),
               check.attributes = FALSE)
  ## small whole doubles: the same blocks as the integer column
  expect_identical(levels(blocks_of(c(3, 1, 2, 10, 1, 3))$id),
                   c('1', '2', '3', '10'))
})

test_that("codes out of the integer range are distinct blocks, not converted", {
  res <- blocks_of(c(3e9, 4e9, 3e9, 1, 4e9, 1))
  expect_identical(levels(res$id), c('1', '3e+09', '4e+09'))
  expect_equal(res$Z,
               rbind(c(0, 1, 0),
                     c(0, 0, 1),
                     c(0, 1, 0),
                     c(1, 0, 0),
                     c(0, 0, 1),
                     c(1, 0, 0)),
               check.attributes = FALSE)
})

test_that("a column with some codes not whole is not converted at all", {
  res <- blocks_of(c(1, 1.5, 2, 1, 2, 1.5))
  expect_identical(levels(res$id), c('1', '1.5', '2'))
  expect_equal(res$Z,
               rbind(c(1, 0, 0),
                     c(0, 1, 0),
                     c(0, 0, 1),
                     c(1, 0, 0),
                     c(0, 0, 1),
                     c(0, 1, 0)),
               check.attributes = FALSE)
})

test_that("a NaN code is missing, also among codes that are not whole", {
  ## 1.5 and 2.5 are blocks; the NaN records (2 and 6) are in no block
  res <- blocks_of(c(1.5, NaN, 2.5, 1.5, 2.5, NaN))
  expect_identical(levels(res$id), c('1.5', '2.5'))
  expect_equal(res$Z,
               rbind(c(1, 0),
                     c(0, 0),
                     c(0, 1),
                     c(1, 0),
                     c(0, 1),
                     c(0, 0)),
               check.attributes = FALSE)
  expect_identical(colnames(res$Z), c('1.5', '2.5'))
  ## and among whole codes
  res <- blocks_of(c(1, NaN, 2, 1, 2, NaN))
  expect_identical(levels(res$id), c('1', '2'))
  expect_equal(unname(res$Z[c(2, 6), ]), matrix(0, 2, 2))
})

test_that("a Date column is grouped by its dates", {
  res <- blocks_of(as.Date('2020-01-01') + c(0, 1, 0, 1, 2, 2))
  expect_identical(levels(res$id),
                   c('2020-01-01', '2020-01-02', '2020-01-03'))
  expect_equal(res$Z,
               rbind(c(1, 0, 0),
                     c(0, 1, 0),
                     c(1, 0, 0),
                     c(0, 1, 0),
                     c(0, 0, 1),
                     c(0, 0, 1)),
               check.attributes = FALSE)
})

test_that("infinite block codes are refused, naming the column and values", {
  expect_error(blocks_of(c(1, Inf, 2, -Inf, 1, 2)),
               "variable 'b' .* non-finite .*Inf, -Inf")
  expect_error(blocks_of(c(1.5, Inf, 2.5, 1.5, 2.5, NA)),
               "variable 'b' .* non-finite .*Inf")
})

test_that("NaN is missing and Inf refused also in a classed column", {
  ## records 2 and 6 are NaN: in no block
  res <- blocks_of(as.Date('2020-01-01') + c(0, NaN, 1, 0, 1, NaN))
  expect_identical(levels(res$id), c('2020-01-01', '2020-01-02'))
  expect_equal(res$Z,
               rbind(c(1, 0),
                     c(0, 0),
                     c(0, 1),
                     c(1, 0),
                     c(0, 1),
                     c(0, 0)),
               check.attributes = FALSE)
  res <- blocks_of(I(c(1.5, NaN, 2.5, 1.5, 2.5, NaN)))
  expect_identical(levels(res$id), c('1.5', '2.5'))
  expect_equal(res$Z,
               rbind(c(1, 0),
                     c(0, 0),
                     c(0, 1),
                     c(1, 0),
                     c(0, 1),
                     c(0, 0)),
               check.attributes = FALSE)
  ## the values are named as numbers, not as dates
  expect_error(blocks_of(as.Date('2020-01-01') + c(0, Inf, 1, 0, -Inf, 1)),
               "variable 'b' .* non-finite codes \\(Inf, -Inf\\)")
  expect_error(blocks_of(I(c(1.5, Inf, 2.5, 1.5, 2.5, 1.5))),
               "variable 'b' .* non-finite codes \\(Inf\\)")
})
