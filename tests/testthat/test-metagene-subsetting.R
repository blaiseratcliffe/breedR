test_that("a founder-free spatial metagene can be converted and subset again", {
  data("m1", package = "breedR", envir = environment())
  offspring <- which(m1$gen != 0)
  coords <- sp::coordinates(m1)
  child <- m1[offspring, ]
  converted <- as.data.frame(child)
  expect_identical(converted$self, m1$self[offspring])
  expect_equal(unname(as.matrix(converted[, 1:2])), unname(coords))

  rows <- c(5L, 2L)
  repeated <- as.data.frame(child[rows, ])
  expect_identical(repeated$self, m1$self[offspring[rows]])
  expect_equal(unname(as.matrix(repeated[, 1:2])),
               unname(coords[rows, , drop = FALSE]))
})

test_that("spatial coordinates follow reordered records with an intervening founder", {
  data("m1", package = "breedR", envir = environment())
  offspring <- which(m1$gen != 0)
  founder <- which(m1$gen == 0)[1]
  rows <- c(offspring[5], founder, offspring[2])
  reordered <- m1[rows, ]
  converted <- as.data.frame(reordered, exclude.founders = FALSE)
  coords <- sp::coordinates(m1)[c(5L, 2L), , drop = FALSE]
  expect_identical(converted$self, m1$self[rows])
  expect_true(all(is.na(converted[2, 1:2])))
  expect_equal(unname(as.matrix(converted[c(1, 3), 1:2])), unname(coords))
  expect_equal(unname(as.matrix(as.data.frame(reordered)[, 1:2])), unname(coords))
})

test_that("mismatched spatial position counts fail without recycling", {
  data("m1", package = "breedR", envir = environment())
  founders <- which(m1$gen == 0)[1:3]
  offspring <- which(m1$gen != 0)[1:10]
  selected <- m1[c(founders, offspring), ]
  selected$spatial$spatial.points <- selected$spatial$spatial.points[1:5]

  expect_error(as.data.frame(selected, exclude.founders = FALSE),
               "5 positions for 10 non-founders", fixed = TRUE)
})

test_that("conversion of a founder-only subset retains spatial column names", {
  data("m1", package = "breedR", envir = environment())
  selected <- m1[which(m1$gen == 0)[1:3], ]
  converted <- as.data.frame(selected, exclude.founders = FALSE)

  expect_identical(names(converted)[1:2], colnames(sp::coordinates(m1)))
  expect_true(all(is.na(converted[, 1:2])))
})
