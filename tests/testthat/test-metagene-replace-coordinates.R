## coordinates<- for metagene objects (#160)

test_that("replacing the coordinates of a metagene object stops", {
  for (name in c("m1", "m4")) {
    data(list = name, package = "breedR", envir = environment())
    x <- original <- get(name)
    xy <- unclass(original)$spatial$spatial.points@coords
    msg <- "Replacing the coordinates of a metagene object is not supported"
    expect_error(sp::coordinates(x) <- xy, msg, fixed = TRUE)
    expect_error(sp::coordinates(x) <- as.data.frame(xy[, 2:1]), msg, fixed = TRUE)
    expect_identical(x, original)
  }
})

test_that("nor can they be given to one without a spatial structure", {
  data("m1", package = "breedR", envir = environment())
  x <- unclass(m1)
  x$spatial <- NULL
  x <- original <- structure(x, class = "metagene")
  expect_error(sp::coordinates(x) <- data.frame(irow = 1, icol = 1),
               "not supported", fixed = TRUE)
  expect_identical(x, original)
})
