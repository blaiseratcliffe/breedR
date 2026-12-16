context("A pedigree object with a label above the integer range is refused without exhausting memory (#254)")

## The message build_pedigree() gives for a data frame (#67), naming the codes.
## Written out by hand, not built from .Machine$integer.max.
big_msg <- function(codes)
  paste0("Pedigree codes must not exceed .Machine$integer.max (2147483647). ",
         "Codes out of range: ", codes)
## build_pedigree()'s messages for a code below 1 (#50) and for one that is
## not whole (#243)
low_msg <- "Individual codes must be 1 or greater (0 marks an unknown parent)"
frac_msg <- function(codes)
  paste0("Pedigree codes must be whole numbers. Codes that are not: ", codes)

## Runs `expr` with the vector heap capped 1 GB above its current size, and
## restores the cap after. On main, check_pedigree() built seq(1, 3e9) as a
## vector of doubles (24 GB, then 12 GB more as integers) before it found
## the codes were not consecutive; under the cap that stops at once with
## "vector memory limit ... reached" instead of exhausting the machine.
with_vsize_cap <- function(expr) {
  old <- mem.maxVSize()
  on.exit(mem.maxVSize(old), add = TRUE)
  mem.maxVSize(min(old, gc()[2, 4] + 1000))
  ## never run these inputs uncapped
  stopifnot(is.finite(mem.maxVSize()))
  expr
}

## Founders 1, 2, 3; 4 = 1 x 2; 5 = 1 x 3; 6 = 4 x 5. `lab` relabels them.
## pedigreemm::pedigree() takes the parents by label.
ped_obj <- function(lab = 1:6)
  pedigreemm::pedigree(sire  = c(NA, NA, NA, lab[1], lab[1], lab[4]),
                       dam   = c(NA, NA, NA, lab[2], lab[3], lab[5]),
                       label = lab)

## check_genetic() of a column of ids; returns the genetic specification
spec_of <- function(ped, id) {
  dat <- data.frame(id = id, y = seq_along(id) / 10)
  check_genetic(model = 'add_animal', pedigree = ped, id = 'id',
                data = dat, response = dat$y)
}

test_that("check_genetic() refuses a pedigree object with a label above the integer range by name", {
  ## the example of the issue
  ped <- pedigreemm::pedigree(sire = c(NA, NA, 1L), dam = c(NA, NA, 2L),
                              label = c(1, 2, 3e9))
  with_vsize_cap({
    expect_error(spec_of(ped, c(3e9, 1, 2)), big_msg('3000000000'), fixed = TRUE)
    ## no record on it: the pedigree itself still carries a code it cannot use
    expect_error(spec_of(ped, c(1, 2)), big_msg('3000000000'), fixed = TRUE)
    ## the ids given as a vector of codes
    expect_error(check_genetic(model = 'add_animal', pedigree = ped,
                               id = c(1, 2), response = 1:2),
                 big_msg('3000000000'), fixed = TRUE)
    ## a parent, and several codes, named once each and sorted; the first
    ## above the integer range is 2147483648
    expect_error(spec_of(ped_obj(c(1, 2, 4e9, 2147483648, 5, 6)), c(1, 6)),
                 'Codes out of range: 2147483648, 4000000000$')
  })
})

test_that("labels that made check_pedigree() build a long vector from the first code are refused by build_pedigree()'s messages", {
  ## seq() from a first code that is not whole, or below the integer range,
  ## was a vector of doubles as long as the range of the codes too
  with_vsize_cap({
    expect_error(spec_of(ped_obj(c(1.5, 2:5, 3e8)), 2:5), frac_msg('1.5'),
                 fixed = TRUE)
    expect_error(spec_of(pedigreemm::pedigree(sire = c(NA, NA, -3e9),
                                              dam = c(NA, NA, 1),
                                              label = c(-3e9, 1, 2)), 1:2),
                 low_msg, fixed = TRUE)
  })
})

test_that("remlf90() and gibbsf90() refuse a pedigree object with a label above the integer range before building the model", {
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        build.effects = function(...) stop('model built'),
                        .package = 'breedR')
  bin <- tempfile('fake_bin_'); dir.create(bin)
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  dat <- data.frame(id = rep(1:6, each = 5), y = sin(1:30))
  fits <- list(
    remlf90  = function(ped) remlf90(y ~ 1, data = dat, method = 'em',
                                     genetic = list(model = 'add_animal',
                                                    pedigree = ped, id = 'id')),
    gibbsf90 = function(ped) gibbsf90(y ~ 1, data = dat, n_samples = 10,
                                      breedR.bin = bin,
                                      genetic = list(model = 'add_animal',
                                                     pedigree = ped, id = 'id')))
  for (fit in fits) {
    ## the same pedigree with labels in range reaches the model
    expect_error(fit(ped_obj(1:6)), 'model built', fixed = TRUE)
    with_vsize_cap(
      expect_error(fit(ped_obj(c(1:5, 3e9))), big_msg('3000000000'),
                   fixed = TRUE))
  }
})

## Option A only (the fix in check_pedigree()): drop this test under option B
test_that("check_pedigree() reports a code above the integer range as not consecutive, without building a vector of its range", {
  all_true <- c(full_ped = TRUE, offsp_follows = TRUE, codes_sorted = TRUE,
                codes_consecutive = TRUE)
  not_consec <- replace(all_true, 'codes_consecutive', FALSE)
  with_vsize_cap({
    ## no warning either: main coerced the codes with as.integer() first
    expect_identical(expect_silent(check_pedigree(
      pedigreemm::pedigree(sire = c(NA, NA, 1L), dam = c(NA, NA, 2L),
                           label = c(1, 2, 3e9)))), not_consec)
    expect_identical(expect_silent(check_pedigree(
      data.frame(self = c(1, 2, 3e9), sire = c(0, 0, 1), dam = c(0, 0, 2)))),
      not_consec)
    expect_identical(check_pedigree(ped_obj(c(1:5, 2147483648))), not_consec)
    ## the largest code in range was checked without building it before too
    expect_identical(check_pedigree(ped_obj(c(1:5, 2147483647))), not_consec)
  })
})

test_that("a data frame with a code above the integer range is refused as before", {
  df <- data.frame(self = c(1, 2, 3e9), sire = c(NA, NA, 1), dam = c(NA, NA, 2))
  with_vsize_cap({
    expect_error(build_pedigree(1:3, data = df), big_msg('3000000000'),
                 fixed = TRUE)
    expect_error(spec_of(df, c(1, 2)), big_msg('3000000000'), fixed = TRUE)
  })
})

test_that("pedigree objects with labels in range give the same specification as before", {
  ## Expected written by hand: no recoding, record k on the k-th individual
  expected <- ped_obj(1:6)
  for (lab in list(1:6, as.numeric(1:6))) {
    spec <- spec_of(ped_obj(lab), c(6, 1, 5, 5))
    expect_identical(spec$pedigree, expected)
    expect_identical(spec$id, c(6L, 1L, 5L, 5L))
  }
  ## Labels 10..60, and a label pedigreemm stores as "1e+05", are recoded to
  ## 1..6, with the map written by hand
  for (lab in list(1:6 * 10, c(1:5, 1e5))) {
    expect_warning(spec <- spec_of(ped_obj(lab), lab[c(6, 1, 5, 5)]), 'recoded')
    expect_identical(spec$pedigree, structure(expected, map = 
                       replace(rep(NA_integer_, max(lab)), lab, 1:6)))
    expect_identical(spec$id, as.integer(lab[c(6, 1, 5, 5)]))
    expect_identical(pedigree_index(spec$pedigree, spec$id), c(6L, 1L, 5L, 5L))
  }
})
