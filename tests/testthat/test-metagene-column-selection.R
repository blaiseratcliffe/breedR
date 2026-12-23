## Column selections of a metagene object (#195). What is expected is computed
## from the elements of the shipped objects, never through `[`, `$` or
## as.data.frame() of the class.

shipped <- function(name) {
  data(list = name, package = "breedR", envir = environment())
  unclass(get(name))
}

## Positions stored in x, one row per non-founder, named by its self code
stored_positions <- function(x) {
  x <- unclass(x)
  pos <- x$spatial$spatial.points@coords
  offspring <- x$Data$gen != 0
  stopifnot(nrow(pos) == sum(offspring))
  matrix(pos, ncol = 2,
         dimnames = list(x$Data$self[offspring], c("irow", "icol")))
}

## y holds rows `rows` and columns `cols` (names) of the dataset of `full`,
## and the positions that its individuals have in `full`
expect_selection <- function(y, full, rows, cols, info) {
  expect_s3_class(y, "metagene")
  expected <- droplevels(full$Data[rows, cols, drop = FALSE])
  expect_identical(names(unclass(y)$Data), cols, info = info)
  expect_equal(unclass(y)$Data, expected, info = info)
  expect_identical(nindividuals(y), length(rows), info = info)
  offspring <- expected$gen != 0
  ref <- stored_positions(full)[as.character(expected$self[offspring]), ,
                                drop = FALSE]
  expect_equal(stored_positions(y), ref, info = info)
  expect_equal(unname(sp::coordinates(y)), unname(ref), info = info)
}

required <- c("self", "dad", "mum", "gen")

test_that("columns are selected from the dataset and positions follow the rows", {
  for (name in c("m1", "m4")) {
    full <- shipped(name)
    x <- structure(full, class = "metagene")
    all.cols <- names(full$Data)
    rows <- list("no founders"        = 161:165,
                 "founders first"     = c(1:3, 161:165),
                 "founders between"   = c(170L, 2L, 165L, 1L, 161L),
                 "repeated"           = c(163L, 163L, 1L, 161L))
    cols <- list("names"             = required,
                 "names, reordered"  = c("phe_X", "gen", "mum", "self", "dad"),
                 "integer"           = 1:4,
                 "integer, more"     = c(1:4, 11L),
                 "logical"           = all.cols %in% c(required, "sex"),
                 "negative"          = -(5:8),
                 "negative, last"    = -length(all.cols))
    for (r in names(rows)) for (k in names(cols)) {
      j <- cols[[k]]
      j.names <- if (is.character(j)) j else all.cols[j]
      expect_selection(x[rows[[r]], j], full, rows[[r]], j.names,
                       info = paste(name, r, k, sep = ", "))
    }
    ## rows not given
    for (k in names(cols)) {
      j <- cols[[k]]
      j.names <- if (is.character(j)) j else all.cols[j]
      expect_selection(x[, j], full, seq_len(nrow(full$Data)), j.names,
                       info = paste(name, "all rows", k, sep = ", "))
    }
  }
})

test_that("a selection of columns converts to a data frame with its positions", {
  full <- shipped("m1")
  x <- structure(full, class = "metagene")
  rows <- c(170L, 2L, 165L, 1L, 161L)
  s <- x[rows, c(required, "phe_X")]
  ref <- stored_positions(full)

  all <- as.data.frame(s, exclude.founders = FALSE)
  expect_identical(names(all), c("irow", "icol", required, "phe_X"))
  expect_identical(all$self, full$Data$self[rows])
  expect_equal(all$phe_X, full$Data$phe_X[rows])
  expect_equal(unname(as.matrix(all[c(1, 3, 5), 1:2])),
               unname(ref[c("170", "165", "161"), ]))
  expect_true(all(is.na(all[c(2, 4), 1:2])))

  noF <- as.data.frame(s)
  expect_identical(noF$self, c(170L, 165L, 161L))
  expect_equal(unname(as.matrix(noF[, 1:2])),
               unname(ref[c("170", "165", "161"), ]))

  ## a subset of the selection
  expect_selection(s[c(5, 3), required], full, rows[c(5, 3)], required,
                   info = "subset of a selection")
})

test_that("a selection that drops self, dad, mum or gen stops and names them", {
  x <- structure(shipped("m1"), class = "metagene")
  expect_error(x[161:165, -1], "drops 'self'.", fixed = TRUE)
  expect_error(x[161:165, 1:2], "drops 'mum', 'gen'.", fixed = TRUE)
  expect_error(x[161:165, "phe_X"], "drops 'self', 'dad', 'mum', 'gen'.",
               fixed = TRUE)
  expect_error(x[, c("self", "dad", "mum", "sex")], "drops 'gen'.", fixed = TRUE)
  expect_error(x[161:165, setdiff(names(unclass(x)$Data), c("dad", "rank"))],
               "drops 'dad'.", fixed = TRUE)
  ## as.data.frame(x) leaves the founders out: its rows are not those of x
  expect_error(x[161:165, "phe_X"], "Select the columns from x$Data instead",
               fixed = TRUE)
})

test_that("positions are not columns of the dataset", {
  x <- structure(shipped("m1"), class = "metagene")
  expect_error(x[161:165, c("irow", "icol", required)],
               "undefined columns selected")
  expect_error(x[161:165, c(required, "nothing")], "undefined columns selected")
  expect_error(x[161:165, 1:17], "undefined columns selected")
})

test_that("drop does not change the class of the result", {
  full <- shipped("m1")
  x <- structure(full, class = "metagene")
  expect_identical(x[161:165, , drop = TRUE], x[161:165, ])
  expect_identical(x[161:165, , drop = FALSE], x[161:165, ])
  expect_selection(x[161, , drop = TRUE], full, 161L, names(full$Data),
                   info = "one individual")
  expect_selection(x[161, required, drop = TRUE], full, 161L, required,
                   info = "one individual, four columns")
  expect_silent(s <- x[required, drop = TRUE])
  expect_identical(s, x[, required])
})

test_that("a single index selects columns, as in a data frame", {
  full <- shipped("m1")
  x <- structure(full, class = "metagene")
  every <- seq_len(nrow(full$Data))
  expect_selection(x[required], full, every, required, info = "names")
  expect_selection(x[1:5], full, every, names(full$Data)[1:5], info = "integer")
  expect_selection(x[-(5:8)], full, every, names(full$Data)[-(5:8)],
                   info = "negative")
  expect_selection(x[required, drop = FALSE], full, every, required,
                   info = "with drop")
  expect_error(x["self"], "drops 'dad', 'mum', 'gen'.", fixed = TRUE)
  expect_error(x[161:165], "undefined columns selected")
})
