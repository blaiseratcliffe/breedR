context("fitted()")

## A fit built by hand, without the backend: an intercept and a random
## effect of 'group', with given estimates
fit_group <- function(data, fixed, intercept, u, traits = NULL) {
  mf <- build.mf(call('remlf90', fixed = fixed, random = ~ group,
                      data = quote(data)))
  ntraits <- length(intercept)
  effects <- build.effects(mf, NULL, NULL, NULL,
                           list(group = diag(ntraits)))
  estimate <- function(v, labels)
    data.frame(value = v, s.e. = 1, row.names = labels)
  lv <- levels(data$group)
  structure(
    list(mf = mf, effects = effects, components = list(pedigree = FALSE),
         fixed = list(Intercept = lapply(intercept, estimate, '1')),
         ranef = list(group = lapply(u, estimate, lv))),
    class = c('breedR', 'remlf90'))
}

test_that("fitted() is named by the row names of the data, as residuals() (#198)", {
  full <- data.frame(y = c(11, 4, 19, 7, 15, 9, 2, 13),
                     group = factor(c('a', 'b', 'c', 'a', 'b', 'c', 'a', 'b')))
  ## A subset in another order: row "2" is the 4th record, "4" the 2nd
  d <- full[c(8, 4, 6, 2, 1), ]
  d$y[3] <- NA
  u <- c(a = -1, b = 0, c = 2)
  fit <- fit_group(d, y ~ 1, 10, list(u))
  expected <- setNames(10 + u[as.character(d$group)], rownames(d))

  f <- fitted(fit)
  expect_identical(names(f), rownames(d))
  expect_identical(names(f), names(residuals(fit)))
  ## The values and their order are those of the records
  expect_equal(f, expected)
  ## A lookup by row name finds the record with that row name
  expect_equal(f[c("2", "4", "1")], expected[c("2", "4", "1")])
  expect_equal(f[["2"]] + residuals(fit)[["2"]], d["2", "y"])
  ## A missing response has a fitted value, under its own name
  expect_equal(f[["6"]], 12)
})

test_that("multi-trait fitted() has the row names of the data, as residuals() (#198)", {
  full <- data.frame(y1 = c(11, 4, 19, 7, 15, 9, 2, 13),
                     y2 = c(1, 3, 2, 5, 4, 6, 8, 7),
                     group = factor(c('a', 'b', 'c', 'a', 'b', 'c', 'a', 'b')))
  d <- full[c(8, 4, 6, 2, 1), ]
  d$y1[3] <- NA
  u <- list(y1 = c(a = -1, b = 0, c = 2), y2 = c(a = 3, b = -3, c = 0))
  fit <- fit_group(d, cbind(y1, y2) ~ 1, c(y1 = 10, y2 = 20), u)
  g <- as.character(d$group)
  expected <- cbind(y1 = 10 + u$y1[g], y2 = 20 + u$y2[g])
  rownames(expected) <- rownames(d)

  f <- fitted(fit)
  expect_identical(dimnames(f), list(rownames(d), c('y1', 'y2')))
  expect_identical(dimnames(f), dimnames(residuals(fit)))
  expect_equal(f, expected)
  expect_equal(f[c("2", "4", "1"), ], expected[c("2", "4", "1"), ])
})
