## Heritabilities printed by summary() of a metagene object (#350): the variance
## of the breeding values over that of the phenotypes, both of the same
## individuals. What is expected is computed from the data of the shipped
## objects by self code, never from summary() or its tables.

data("m1", package = "breedR", envir = environment())
data("m4", package = "breedR", envir = environment())

## the lines printed under the heading of the heritabilities
printed_h2 <- function(x) {
  out <- utils::capture.output(print(summary(x)))
  trimws(out[-seq_len(grep("^Heritability", out))], "right")
}

## the same lines for the individuals of `full` with the codes in `self`.
## The founders have no phenotype: they are in neither variance, and a group
## with founders only has no value.
expected_h2 <- function(full, self) {
  d <- unclass(full)$Data
  d <- d[match(self, d$self), ]
  gen <- as.integer(as.character(d$gen))
  sex <- as.character(d$sex)
  ratio <- function(group) {
    group <- group & gen > 0
    if (!any(group)) return(NA_real_)
    var(d$BV_X[group]) / var(d$phe_X[group])
  }
  by <- function(group) {
    found <- as.character(sort(unique(group)))
    vapply(stats::setNames(found, found), function(g) ratio(group == g), 0)
  }
  lines <- c("global (exc. founders) :",
             utils::capture.output(print(ratio(rep(TRUE, length(gen))))))
  ## by generation when the highest is 2 or more
  if (max(gen) > 1)
    lines <- c(lines, "generation :", utils::capture.output(print(by(gen))))
  lines <- c(lines, "sex (exc. founders) :",
             utils::capture.output(print(by(sex))))
  trimws(lines, "right")
}

## codes of the individuals of `full` in the generations `g` and of the sex `s`
codes <- function(full, g = 0:4, s = c("f", "m")) {
  d <- unclass(full)$Data
  d$self[as.character(d$gen) %in% g & as.character(d$sex) %in% s]
}

## the individuals with these codes, in that order
individuals <- function(full, self) full[match(self, unclass(full)$Data$self), ]

test_that("heritabilities are those of the individuals with phenotypes", {
  for (name in c("m1", "m4")) {
    full <- get(name)
    last <- if (name == "m1") 1 else 4
    all <- codes(full)
    mixed <- all[c(rbind(1600:1501, 1:100))]
    cases <- list(
      "whole"                                = all,
      "out of order"                         = rev(all),
      "founders in the middle"               = mixed,
      "founders, males of the last"   = c(codes(full, 0), codes(full, last, "m")),
      "founders, females of the last" = c(codes(full, 0), codes(full, last, "f")),
      "female founders, males of the last" =
        c(codes(full, 0, "f"), codes(full, last, "m")),
      "males only"                           = codes(full, s = "m"),
      "descendants only"                     = codes(full, 1:4),
      "the last generation"                  = codes(full, last),
      "males of the last generation"         = codes(full, last, "m"),
      "one female with a phenotype" =
        c(codes(full, 0:1, "m"), codes(full, 0, "f"), codes(full, 1, "f")[7]),
      "founders and one descendant"          = c(codes(full, 0), 200),
      "founders only"                        = codes(full, 0),
      "repeated"                             = c(1:20, 200:260, 200:230, 1:5))
    for (case in names(cases)) {
      expect_identical(printed_h2(individuals(full, cases[[case]])),
                       expected_h2(full, cases[[case]]),
                       info = paste(name, case, sep = ", "))
    }
    ## a subset of a subset
    expect_identical(printed_h2(individuals(full, mixed)[c(150:31), ]),
                     expected_h2(full, mixed[150:31]), info = name)
  }
  ## generations missing, and one with a single individual
  patterns <- list(codes(m4, c(0, 3)), c(codes(m4, 0:3), codes(m4, 4)[11]),
                   codes(m4, 0:1))
  for (self in patterns)
    expect_identical(printed_h2(individuals(m4, self)), expected_h2(m4, self))
})

test_that("a sex without phenotypes does not take those of the other sex", {
  ## the case of the issue: no descendant is a female
  s <- m4[m4$gen == 0 | (m4$gen == 4 & m4$sex == "m"), ]
  expect_identical(printed_h2(s),
                   c("global (exc. founders) :", "[1] 0.2444652",
                     "generation :", "        0         4", "       NA 0.2444652",
                     "sex (exc. founders) :", "        f         m",
                     "       NA 0.2444652"))
})

test_that("they do not depend on the values of the founders", {
  for (full in list(m1, m4)) {
    x <- unclass(full)
    x$spatial <- NULL
    founders <- x$Data$gen == 0
    x$Data$BV_X[founders] <- 100 * x$Data$BV_X[founders]
    x$Data$phe_X[founders] <- x$Data$BV_X[founders]
    expect_identical(printed_h2(structure(x, class = "metagene")),
                     expected_h2(full, x$Data$self))
  }
})

test_that("they are right in a population small enough to check by hand", {
  ## breeding values of the descendants: 0, 2 (f) and 1, 3 (m), with variances
  ## 2 and 2, and 5/3 together; phenotypes: 0, 4 (f) and 0, 3 (m), with
  ## variances 8 and 9/2, and 17/4 together
  dat <- data.frame(self = 1:6, dad = c(0, 0, 1, 1, 1, 1),
                    mum = c(0, 0, 2, 2, 2, 2),
                    gen = factor(c(0, 0, 1, 1, 1, 1), ordered = TRUE),
                    sex = c("m", "f", "m", "f", "m", "f"),
                    BV_X = c(-50, 70, 1, 0, 3, 2),
                    phe_X = c(-50, 70, 0, 0, 3, 4))
  x <- structure(list(n.traits = 1L, n.generations = 1L, n.individuals = 6L,
                      Data = dat), class = "metagene")
  expect_identical(printed_h2(x),
                   c("global (exc. founders) :", "[1] 0.3921569",
                     "sex (exc. founders) :", "        f         m",
                     "0.2500000 0.4444444"))
})
