## metagene objects without a spatial structure, as read.metagene() returns
## them, and subsets with founders only (#182)

data("m1", package = "breedR", envir = environment())
data("m4", package = "breedR", envir = environment())

without_spatial <- function(x) {
  x <- unclass(x)
  x$spatial <- NULL
  structure(x, class = "metagene")
}

## 4 founders and 8 descendants in the layout of a Metagene output file
small_file <- function() {
  self <- 1:12
  gen <- rep(0:1, c(4, 8))
  bv <- c(-4, 5, 10, -7, 1, 3, -2, 6, 0, 4, 8, -5)
  phe <- bv + c(0, 0, 0, 0, 2.5, -1, 3, 0.5, -4, 1.5, -2, 6)
  sex <- c("m", "m", "f", "f", rep(c("m", "f"), 4))
  zero <- rep(0, 12)
  tab <- data.frame(self, dad = c(0, 0, 0, 0, rep(1:2, 4)),
                    mum = c(0, 0, 0, 0, rep(3:4, each = 4)), gen, rank = 1,
                    contrib = 0, succ_gamet = 0, pop = 1, BV_X = bv, BV_Y = zero,
                    Dom_X = zero, Dom_Y = zero, phe_X = phe, phe_Y = zero,
                    indx_X = phe, indx_Y = zero, indx_XY = zero, fiped = zero,
                    fimol = zero, sex)
  f <- tempfile(fileext = ".002")
  writeLines(c("metagenev53", "FILE insim.002", "",
               "Tmax:                                                 1",
               "Nloci_neu:                                          100",
               "Nloci_sel:                                          100", "",
               "pedigree", paste(names(tab), collapse = ","),
               do.call(paste, tab)), f)
  list(file = f, tab = tab)
}

test_that("the methods work on an object read by read.metagene()", {
  small <- small_file()
  on.exit(unlink(small$file))
  x <- read.metagene(small$file)
  tab <- small$tab
  expect_false("spatial" %in% names(x))

  d <- as.data.frame(x)
  expect_equal(d, droplevels(unclass(x)$Data[5:12, ]))
  expect_equal(d$self, 5:12)
  expect_equal(d$phe_X, tab$phe_X[5:12])
  expect_false(any(c("irow", "icol", "spatial") %in% names(d)))

  s <- x[c(12, 2, 7), ]
  expect_identical(names(s), names(x))
  expect_identical(names(s$Data), names(x$Data))
  expect_equal(s$self, c(12, 2, 7))
  expect_equal(s$BV_X, tab$BV_X[c(12, 2, 7)])
  expect_error(sp::coordinates(s), "no spatial structure")
  ## with a selection of columns too
  cols <- c("self", "dad", "mum", "gen", "phe_X")
  s <- x[c(12, 2, 7), cols]
  expect_identical(names(s), names(x))
  expect_identical(names(s$Data), cols)
  expect_equal(s$phe_X, tab$phe_X[c(12, 2, 7)])

  sm <- summary(x)
  expect_equal(sm$breeding.values$global[, "Mean"], mean(tab$BV_X),
               ignore_attr = TRUE)
  expect_equal(sm$phenotype[["global (exc. founders)"]][, "Var"],
               var(tab$phe_X[5:12]), ignore_attr = TRUE)
  expect_output(print(sm), "Spatial structure *: *No")
  expect_s3_class(plot(x), "ggplot")
  expect_error(plot(x, type = "spatial"), "spatial")

  founders <- x[1:4, ]
  expect_identical(names(founders), names(x))
  expect_silent(d <- as.data.frame(founders))
  expect_identical(dim(d), c(0L, ncol(x$Data)))
  expect_equal(as.data.frame(founders, exclude.founders = FALSE)$self, 1:4)
  expect_output(print(summary(founders)), "Number of generations: +0")
  expect_s3_class(plot(founders), "ggplot")
})

test_that("without a spatial structure the data are those of the full object", {
  for (full in list(m1, m4)) {
    x <- without_spatial(full)
    stored <- unclass(full)$Data
    offspring <- which(stored$gen != 0)
    expect_equal(as.data.frame(x), droplevels(stored[offspring, ]))
    rows <- c(offspring[5], 2L, offspring[c(3, 3)], 1L)
    s <- x[rows, ]
    expect_identical(names(s), names(x))
    expect_equal(unclass(s)$Data, droplevels(stored[rows, ]))
    expect_equal(unclass(s[c(4, 1), ])$Data,
                 droplevels(stored[rows, ][c(4, 1), ]))
    expect_identical(names(x[1:5, ]), names(x))
    expect_equal(summary(x)$breeding.values, summary(full)$breeding.values)
    expect_equal(summary(x)$phenotype, summary(full)$phenotype)
  }
})

test_that("a subset with founders only keeps a spatial structure without points", {
  for (full in list(m1, m4)) {
    stored <- unclass(full)$Data
    rows <- c(3L, 1L, 7L)
    f <- full[rows, ]
    expect_identical(names(f), names(full))
    expect_identical(names(f$spatial), names(full$spatial))
    expect_identical(dim(sp::coordinates(f)), c(0L, 2L))
    expect_identical(colnames(sp::coordinates(f)), c("irow", "icol"))
    expect_s4_class(f$spatial$spatial.points, "SpatialPoints")

    expect_silent(d <- as.data.frame(f))
    expect_identical(nrow(d), 0L)
    expect_identical(names(d), c("irow", "icol", names(stored)))
    d <- as.data.frame(f, exclude.founders = FALSE)
    expect_equal(d[, -(1:2)], droplevels(stored[rows, ]))
    expect_true(all(is.na(d[, 1:2])))

    again <- f[c(3, 1), ]
    expect_equal(unclass(again)$Data, droplevels(stored[c(7, 3), ]))
    expect_identical(dim(sp::coordinates(again)), c(0L, 2L))

    cols <- c("self", "dad", "mum", "gen")
    expect_equal(unclass(full[rows, cols])$Data, droplevels(stored[rows, cols]))
    expect_identical(dim(sp::coordinates(full[rows, cols])), c(0L, 2L))
  }
})

test_that("summary() and plot() work on a subset with founders only", {
  for (full in list(m1, m4)) {
    f <- full[1:20, ]
    bv <- unclass(full)$Data$BV_X[1:20]
    sm <- summary(f)
    expect_equal(sm$breeding.values$global[, c("Mean", "Var")],
                 c(Mean = mean(bv), Var = var(bv)))
    expect_identical(names(sm$phenotype),
                     c("global (exc. founders)", "sex (exc. founders)"))
    for (tab in sm$phenotype) {
      expect_identical(dim(tab), c(0L, 8L))
      expect_identical(colnames(tab), colnames(sm$breeding.values$global))
    }
    expect_output(print(sm), "Heritability")
    expect_s3_class(plot(f), "ggplot")
    expect_error(plot(f, type = "spatial"), "nothing to plot")
  }
})
