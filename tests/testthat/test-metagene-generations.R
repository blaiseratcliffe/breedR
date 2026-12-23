## Number of generations of a subset of a metagene object (#194). What is
## expected comes from the data of the shipped objects.

data("m1", package = "breedR", envir = environment())
data("m4", package = "breedR", envir = environment())

## generation numbers of the individuals in rows `rows`, from the stored data
gens_of <- function(x, rows) {
  as.integer(as.character(unclass(x)$Data$gen[rows]))
}

g1 <- gens_of(m1, TRUE)
g4 <- gens_of(m4, TRUE)

subsets <- list(
  list("m1, all rows",             m1, seq_along(g1)),
  list("m1, some founders",        m1, c(1:5, 161:170)),
  list("m1, no founders",          m1, which(g1 == 1)),
  list("m1, reordered",            m1, order(unclass(m1)$Data$phe_X)),
  list("m4, all rows",             m4, seq_along(g4)),
  list("m4, up to 2",              m4, which(g4 <= 2)),
  list("m4, up to 1",              m4, which(g4 <= 1)),
  list("m4, 0 and 3",              m4, which(g4 %in% c(0, 3))),
  list("m4, 3",                    m4, which(g4 == 3)),
  list("m4, reordered",            m4, order(unclass(m4)$Data$phe_X)))

test_that("the number of generations of a subset is its highest generation", {
  for (s in subsets) {
    expect_identical(ngenerations(s[[2]][s[[3]], ]),
                     max(gens_of(s[[2]], s[[3]])), info = s[[1]])
  }
  expect_identical(ngenerations(m1[1:5, ]), 0L)
  expect_identical(ngenerations(m4[1:5, ]), 0L)
})

test_that("it is right in a subset of a subset", {
  upto1 <- which(g4 <= 1)
  expect_identical(ngenerations(m4[upto1, ][1:300, ]), 1L)
  g034 <- which(g4 %in% c(0, 3, 4))
  expect_identical(ngenerations(m4[g034, ][which(g4[g034] <= 3), ]), 3L)
})

test_that("summary() and its print() run on the subsets", {
  second <- list(
    list("m4, up to 1, first 300", m4[which(g4 <= 1), ], 1:300, g4[g4 <= 1]),
    list("m4, 0 and 3 of 0, 3, 4", m4[which(g4 %in% c(0, 3, 4)), ],
         which(g4[g4 %in% c(0, 3, 4)] <= 3), g4[g4 %in% c(0, 3, 4)]))
  for (s in c(subsets, second)) {
    gens <- if (length(s) == 4) s[[4]][s[[3]]] else gens_of(s[[2]], s[[3]])
    bv <- unclass(s[[2]])$Data$BV_X[s[[3]]]
    sm <- summary(s[[2]][s[[3]], ])
    expect_equal(sm$breeding.values$global[, "Mean"], mean(bv), info = s[[1]],
                 ignore_attr = TRUE)
    ## split by generation when the highest is 2 or more
    by.gen <- sm$breeding.values$generation
    if (max(gens) < 2) {
      expect_null(by.gen, info = s[[1]])
    } else {
      expect_identical(rownames(by.gen), as.character(sort(unique(gens))),
                       info = s[[1]])
      expect_equal(as.vector(by.gen[, "Mean"]), as.vector(tapply(bv, gens, mean)),
                   info = s[[1]])
    }
    expect_output(print(sm),
                  paste0("Number of generations: +", max(gens), " *\\n"),
                  info = s[[1]])
  }
})
