## summary() of metagene objects with missing values, without individuals and
## with two traits (#358). The tables and heritabilities expected are computed
## from the stored data by self code. Where only a line of print() is at issue,
## the other lines are compared with those of the same data with one trait.

data("m1", package = "breedR", envir = environment())
data("m4", package = "breedR", envir = environment())

statistics <- c("Mean", "SD", "Var", "Min.", "1st Qu.", "Median", "3rd Qu.",
                "Max.")

## `full` with the phenotypes of the individuals `none` missing, and the rows
## of the individuals `self`, in that order
with_missing <- function(full, none, self = unclass(full)$Data$self) {
  x <- unclass(full)
  x$Data$phe_X[x$Data$self %in% none] <- NA
  structure(x, class = "metagene")[match(self, x$Data$self), ]
}

## the table of `var` for the individuals `self` of the stored data `d`, with a
## row for each group. The count of missing values is a column if there are any
expected_table <- function(d, self, var, by, founders = TRUE) {
  d <- d[match(self, d$self), ]
  if (!founders) d <- d[as.character(d$gen) != "0", ]
  group <- if (by == "global") rep("1", nrow(d)) else as.character(d[[by]])
  rows <- lapply(sort(unique(group)), function(g) {
    all <- as.numeric(d[[var]][group == g])
    v <- all[!is.na(all)]
    q <- unname(quantile(v, c(0, 0.25, 0.5, 0.75, 1)))
    c(mean(v), sd(v), var(v), q, length(all) - length(v))
  })
  tab <- matrix(unlist(rows), ncol = 9, byrow = TRUE,
                dimnames = list(sort(unique(group)), c(statistics, "NA's")))
  if (any(tab[, 9] > 0)) tab else tab[, 1:8, drop = FALSE]
}

expected_tables <- function(d, self) {
  gens <- as.integer(as.character(d$gen[match(self, d$self)]))
  by <- c("global", if (max(gens) > 1) "gen", "sex")
  tabs <- function(var, founders)
    lapply(by, function(b)
      expected_table(d, self, var, b, founders = founders || b == "gen"))
  bv <- tabs("BV_X", TRUE)
  phe <- tabs("phe_X", FALSE)
  names(bv) <- sub("gen", "generation", by)
  names(phe) <- c(global = "global (exc. founders)", gen = "generation",
                  sex = "sex (exc. founders)")[by]
  list(breeding.values = bv, phenotype = phe)
}

## variance of the breeding values over that of the phenotypes, both of the
## descendants with the two values, as printed
expected_h2 <- function(d, self) {
  d <- d[match(self, d$self), ]
  known <- as.character(d$gen) != "0" & !is.na(d$BV_X) & !is.na(d$phe_X)
  ratio <- function(k) {
    k <- k & known
    if (any(k)) var(d$BV_X[k]) / var(d$phe_X[k]) else NA_real_
  }
  by <- function(group) {
    group <- as.character(group)
    found <- sort(unique(group))
    vapply(stats::setNames(found, found), function(g) ratio(group == g), 0)
  }
  show <- function(x) utils::capture.output(print(x))
  gens <- as.integer(as.character(d$gen))
  trimws(c("global (exc. founders) :", show(ratio(TRUE)),
           if (max(gens) > 1) c("generation :", show(by(gens))),
           "sex (exc. founders) :", show(by(d$sex))), "right")
}

printed <- function(x) utils::capture.output(print(summary(x)))
printed_h2 <- function(x) {
  out <- printed(x)
  trimws(out[-seq_len(grep("^Heritability", out))], "right")
}

## codes of the individuals of `d` in the generations `g` and of the sex `s`
codes <- function(d, g = 0:4, s = c("f", "m"))
  d$self[as.character(d$gen) %in% g & as.character(d$sex) %in% s]

## who has no phenotype, and which individuals are summarised
missing_cases <- function(full) {
  d <- unclass(full)$Data
  last <- max(as.integer(as.character(d$gen)))
  above <- d$BV_X > median(d$BV_X[d$gen != 0])
  fifth <- codes(d, 1:4)[c(FALSE, FALSE, TRUE, FALSE, FALSE)]
  mixed <- d$self[c(rbind(1600:1501, 1:100))]
  list("one female"                 = list(codes(d, 1, "f")[1], d$self),
       "one male"                   = list(codes(d, last, "m")[1], d$self),
       "every male"                 = list(codes(d, 1:4, "m"), d$self),
       "every male but one"         = list(codes(d, 1:4, "m")[-5], d$self),
       "a fifth"                    = list(fifth, d$self),
       "a fifth, reversed"          = list(fifth, rev(d$self)),
       "a fifth, founders between"  = list(fifth, mixed),
       "a fifth, repeated"          = list(fifth, c(1:20, 200:260, 200:230)),
       "a fifth, descendants only"  = list(fifth, codes(d, 1:4)),
       "a fifth, one sex"           = list(fifth, codes(d, s = "m")),
       "high breeding values"       = list(d$self[d$gen != 0 & above], d$self),
       "the founders"               = list(codes(d, 0), d$self),
       "the last generation but one" = list(codes(d, last)[-7], d$self),
       "everybody"                  = list(d$self, d$self))
}

test_that("the statistics are those of the values present, under their names", {
  for (name in c("m1", "m4")) {
    full <- get(name)
    cases <- missing_cases(full)
    for (case in names(cases)) {
      none <- cases[[case]][[1]]
      self <- cases[[case]][[2]]
      d <- unclass(full)$Data
      d$phe_X[d$self %in% none] <- NA
      sm <- summary(with_missing(full, none, self))
      expect_equal(unclass(sm)[c("breeding.values", "phenotype")],
                   expected_tables(d, self), tolerance = 1e-12,
                   info = paste(name, case, sep = ", "))
    }
  }
})

test_that("the heritabilities are those of the individuals with both values", {
  for (name in c("m1", "m4")) {
    full <- get(name)
    cases <- missing_cases(full)
    for (case in names(cases)) {
      none <- cases[[case]][[1]]
      self <- cases[[case]][[2]]
      d <- unclass(full)$Data
      d$phe_X[d$self %in% none] <- NA
      expect_identical(printed_h2(with_missing(full, none, self)),
                       expected_h2(d, self),
                       info = paste(name, case, sep = ", "))
    }
  }
})

test_that("a missing breeding value is left out in the same way", {
  x <- unclass(m1)
  male <- codes(x$Data, 1, "m")[2]
  x$Data$BV_X[x$Data$self == male] <- NA
  d <- x$Data
  x <- structure(x, class = "metagene")
  expect_equal(unclass(summary(x))[c("breeding.values", "phenotype")],
               expected_tables(d, d$self), tolerance = 1e-12)
  expect_identical(printed_h2(x), expected_h2(d, d$self))
})

test_that("a column of phenotypes with NA only can be logical", {
  x <- m1
  x$phe_X <- NA
  d <- unclass(m1)$Data
  d$phe_X <- NA_real_
  expect_equal(summary(x)$phenotype, expected_tables(d, d$self)$phenotype)
  expect_identical(printed_h2(x), expected_h2(d, d$self))
})

test_that("without missing values the tables have the eight statistics", {
  for (full in list(m1, m4)) {
    d <- unclass(full)$Data
    for (self in list(d$self, rev(d$self), codes(d, 1:4), codes(d, 0),
                      codes(d, s = "f"), 165L, c(1:20, 200:260, 200:230))) {
      sm <- summary(full[match(self, d$self), ])
      tabs <- unclass(sm)[c("breeding.values", "phenotype")]
      for (tab in unlist(tabs, recursive = FALSE))
        expect_identical(colnames(tab), statistics)
      if (any(d$gen[match(self, d$self)] != 0))
        expect_equal(tabs, expected_tables(d, self), tolerance = 1e-12)
    }
  }
})

test_that("an object without individuals has tables without rows", {
  for (full in list(m1, m4)) {
    x <- full[integer(0), ]
    sm <- summary(x)
    expect_identical(names(sm$breeding.values), c("global", "sex"))
    expect_identical(names(sm$phenotype),
                     c("global (exc. founders)", "sex (exc. founders)"))
    for (tab in c(sm$breeding.values, sm$phenotype)) {
      expect_identical(dim(tab), c(0L, 8L))
      expect_identical(colnames(tab), statistics)
    }
    out <- printed(x)
    expect_match(out, "Number of individuals: +0", all = FALSE)
    expect_identical(out[length(out)], "There are no individuals to summarise.")
  }
})

test_that("columns that are missing from the data still stop summary()", {
  cols <- c("self", "dad", "mum", "gen", "sex", "BV_X", "phe_X")
  for (out in c("sex", "BV_X", "phe_X"))
    expect_error(summary(m1[, setdiff(cols, out)]), "same length", info = out)
})

## 4 founders and 8 descendants in the layout of a Metagene output file.
## Descendants, trait X: breeding values 1 3 -2 6 0 4 8 -5, sexes m f m f ...
small_file <- function(two.traits, no.phenotype = integer(0)) {
  bv.x <- c(-4, 5, 10, -7, 1, 3, -2, 6, 0, 4, 8, -5)
  bv.y <- c(20, 31, 27, 24, 22, 29, 25, 26, 21, 33, 28, 23) * two.traits
  phe.x <- bv.x + c(0, 0, 0, 0, 2.5, -1, 3, 0.5, -4, 1.5, -2, 6)
  phe.y <- bv.y + c(0, 0, 0, 0, -3, 4, 1.5, -2, 5, 0.5, -1, 2) * two.traits
  phe.x[no.phenotype] <- NA
  tab <- data.frame(self = 1:12, dad = c(0, 0, 0, 0, rep(1:2, 4)),
                    mum = c(0, 0, 0, 0, rep(3:4, each = 4)),
                    gen = rep(0:1, c(4, 8)), rank = 1, contrib = 0,
                    succ_gamet = 0, pop = 1, BV_X = bv.x, BV_Y = bv.y,
                    Dom_X = 0, Dom_Y = 0, phe_X = phe.x, phe_Y = phe.y,
                    indx_X = phe.x, indx_Y = phe.y, indx_XY = 0, fiped = 0,
                    fimol = 0,
                    sex = c("m", "m", "f", "f", rep(c("m", "f"), 4)))
  f <- tempfile(fileext = ".002")
  writeLines(c("metagenev53", "FILE insim.002", "",
               "Tmax:                                                 1",
               "Nloci_neu:                                          100",
               "Nloci_sel:                                          100", "",
               "pedigree", paste(names(tab), collapse = ","),
               do.call(paste, tab)), f)
  f
}

test_that("an NA in the file of Metagene is a missing phenotype", {
  ## the males 5, 9 and 11 have the phenotypes 3.5, -4 and 6: mean 11/6,
  ## variance 325/12. Their breeding values 1, 0 and 8 have variance 19
  f <- small_file(FALSE, no.phenotype = 7)
  on.exit(unlink(f))
  x <- read.metagene(f)
  males <- summary(x)$phenotype[["sex (exc. founders)"]]["m", ]
  expect_equal(males, c(Mean = 11 / 6, SD = sqrt(325 / 12), Var = 325 / 12,
                        "Min." = -4, "1st Qu." = -0.25, Median = 3.5,
                        "3rd Qu." = 4.75, "Max." = 6, "NA's" = 1))
  ## females: breeding values 3 6 4 -5, variance 70/3; phenotypes 2 6.5 5.5 1,
  ## variance 85/12
  out <- printed_h2(x)
  expect_equal(scan(text = out[length(out)], quiet = TRUE),
               c((70 / 3) / (85 / 12), 19 / (325 / 12)), tolerance = 1e-6)
})

test_that("with two traits print() says that the first one is summarised", {
  files <- c(small_file(TRUE), small_file(FALSE))
  on.exit(unlink(files))
  two <- read.metagene(files[1])
  one <- read.metagene(files[2])
  expect_equal(two$n.traits, 2)
  d <- unclass(two)$Data
  expect_equal(unclass(summary(two))[c("breeding.values", "phenotype")],
               expected_tables(d, d$self), tolerance = 1e-12)
  line <- "Trait summarised     :  the first one (BV_X and phe_X)"
  out <- printed(two)
  expect_match(out[4], "^Number of traits +: +2")
  expect_identical(out[5], line)
  ## the other lines are those of the same file with one trait
  expect_identical(out[-(4:5)], printed(one)[-4])
  for (x in list(one, m1, m4))
    expect_false(any(grepl("Trait summarised", printed(x))))
})

test_that("an object without the element n.traits is printed", {
  d <- unclass(m1)$Data
  without <- structure(list(n.generations = 1L, n.individuals = nrow(d),
                            Data = d), class = "metagene")
  one <- without
  one$n.traits <- 1L
  traits <- "^Number of traits"
  out <- printed(without)
  expect_identical(grep(traits, out, invert = TRUE, value = TRUE),
                   grep(traits, printed(one), invert = TRUE, value = TRUE))
})
