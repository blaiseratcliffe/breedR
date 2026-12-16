context("build_pedigree() refuses pedigree codes that are not whole numbers (#243)")

## The message build_pedigree() gives, naming the codes
frac_msg <- function(codes)
  paste0("Pedigree codes must be whole numbers. Codes that are not: ", codes)

ped_of <- function(self, sire, dam)
  build_pedigree(1:3, data = data.frame(self = self, sire = sire, dam = dam))

test_that("a fractional code of an individual is refused by name", {
  ## Codes 1..n: 3.5 was stored as label 3, with no message
  expect_error(ped_of(c(1, 2, 3.5), c(0, 0, 1), c(0, 0, 2)),
               frac_msg('3.5'), fixed = TRUE)
  ## Codes the pedigree recodes: the map, indexed by code, took 40.5 as 40
  expect_error(ped_of(c(10, 20, 30, 40.5), c(0, 0, 10, 10), c(0, 0, 20, 20)),
               frac_msg('40.5'), fixed = TRUE)
})

test_that("a fractional parent code is refused by name, in either parent column", {
  expect_error(ped_of(1:3, c(0, 0, 1.5), c(0, 0, 2)), frac_msg('1.5'), fixed = TRUE)
  expect_error(ped_of(1:3, c(0, 0, 1), c(NA, 0, 2.5)), frac_msg('2.5'), fixed = TRUE)
  ## Below 1 but not negative: not an unknown parent either
  expect_error(ped_of(1:3, c(0, 0, 0.5), c(0, 0, 2)), frac_msg('0.5'), fixed = TRUE)
})

test_that("a fractional code whose integer part is another code is refused by name", {
  ## These failed with "all(check_pedigree(pedx)) is not TRUE"
  expect_error(ped_of(c(1, 2, 3, 3.5), c(0, 0, 1, 2), c(0, 0, 2, 1)),
               frac_msg('3.5'), fixed = TRUE)
  expect_error(ped_of(c(1, 2, 3.5, 4), c(0, 0, 1, 3), c(0, 0, 2, 2)),
               frac_msg('3.5'), fixed = TRUE)
})

test_that("the codes are named once each, sorted, the first 10 of them", {
  expect_error(ped_of(c(1, 2, 3.5, 4.5), c(0, 0, 1, 3.5), c(0, 0, 2, 3.5)),
               paste0(frac_msg('3.5, 4.5'), '$'))
  expect_error(ped_of(12:1 + 0.25, 0, 0),
               paste0(frac_msg(toString(1:10 + 0.25)), ', ...'), fixed = TRUE)
})

test_that("check_genetic() refuses a pedigree with a fractional code, instead of fitting id 3 to the individual entered as 3.5", {
  chk <- function(ped, id) {
    dat <- data.frame(id = id, y = seq_along(id))
    check_genetic(model = 'add_animal', pedigree = ped, id = 'id',
                  data = dat, response = dat$y)$id
  }
  p1 <- data.frame(self = c(1, 2, 3.5), sire = c(0, 0, 1), dam = c(0, 0, 2))
  p4 <- data.frame(self = c(10, 20, 30, 40.5), sire = c(0, 0, 10, 10),
                   dam = c(0, 0, 20, 20))
  expect_error(chk(p1, c(3, 1, 2)), frac_msg('3.5'), fixed = TRUE)
  expect_error(chk(p1, c(3.5, 1, 2)), frac_msg('3.5'), fixed = TRUE)
  expect_error(chk(p4, c(40, 30)), frac_msg('40.5'), fixed = TRUE)
})

test_that("a fit refuses a pedigree with a fractional code before the backend", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  fit <- function(ped)
    remlf90(phe_X ~ gg, genetic = list(model = 'add_animal',
                                      pedigree = ped, id = 'self'),
            data = globulus[1:200, ])
  ped_g <- globulus[, c('self', 'dad', 'mum')]
  expect_identical(globulus$self[33], 101L)
  expect_error(fit(ped_g), 'backend reached', fixed = TRUE)
  ## tree 101 entered in the pedigree as 101.5, the data unchanged
  ped_g$self[ped_g$self == 101] <- 101.5
  expect_error(fit(ped_g), frac_msg('101.5'), fixed = TRUE)
})

test_that("pedigrees with whole codes give the same pedigree as before", {
  ## Expected objects written by hand with pedigreemm::pedigree()
  ## Codes 1..n as doubles, unknown parents as 0 and as NA: no map
  expect_identical(
    ped_of(c(1, 2, 3, 4), c(0, NA, 1, 1), c(0, 0, 2, NA)),
    pedigreemm::pedigree(sire = c(NA, NA, 1L, 1L), dam = c(NA, NA, 2L, NA),
                         label = 1:4))
  ## Codes the pedigree recodes, with founders added from the parent columns
  expected <- pedigreemm::pedigree(sire = c(NA, NA, 1L, 1L),
                                   dam = c(NA, NA, 2L, 2L), label = 1:4)
  attr(expected, 'map') <- replace(rep(NA_integer_, 40), c(10, 20, 30, 40), 1:4)
  expect_warning(
    got <- ped_of(c(30, 40), c(10, 10), c(20, 20)), 'recoded')
  expect_identical(got, expected)
  ## Codes of 1e5 and above, stored as doubles (#43), recoded (#50)
  expected <- pedigreemm::pedigree(sire = c(NA, NA, 1L), dam = c(NA, NA, 2L),
                                   label = 1:3)
  attr(expected, 'map') <- replace(rep(NA_integer_, 100001), 99999:100001, 1:3)
  expect_warning(
    got <- ped_of(c(99999, 1e5, 100001), c(0, 0, 99999), c(0, 0, 1e5)), 'recoded')
  expect_identical(got, expected)
  ## An offspring coded below its parents (#49)
  expected <- pedigreemm::pedigree(sire = c(NA, NA, 1L), dam = c(NA, NA, 2L),
                                   label = 1:3)
  attr(expected, 'map') <- c(3L, 1L, 2L)
  expect_warning(got <- ped_of(1:3, c(2, 0, 0), c(3, 0, 0)), 'recoded')
  expect_identical(got, expected)
})
