#### Context: relationship matrices from a pedigree ####
context("Relationship matrices from a pedigree")

## A by the tabular method (Henderson, 1976), independent of the code under
## test: a_ij = (a_j,sire(i) + a_j,dam(i)) / 2 for j < i, and
## a_ii = 1 + a_sire(i),dam(i) / 2, an unknown parent contributing nothing.
## Parents must come before their offspring, as in any 'pedigree' object.
tabular_A <- function(ped) {
  s <- ped@sire
  d <- ped@dam
  n <- length(s)
  A <- matrix(0, n, n)
  for (i in seq_len(n)) {
    for (j in seq_len(i - 1)) {
      A[i, j] <- A[j, i] <- ((if (is.na(s[i])) 0 else A[j, s[i]]) +
                             (if (is.na(d[i])) 0 else A[j, d[i]])) / 2
    }
    A[i, i] <- 1 + if (is.na(s[i]) || is.na(d[i])) 0 else A[s[i], d[i]] / 2
  }
  A
}

## Mrode (2005), example 2.1: an unknown dam (4), and two inbred individuals
## (5 and 6, F = 1/8)
ped_mrode <- pedigreemm::pedigree(sire  = c(NA, NA, 1,  1, 4, 5),
                                  dam   = c(NA, NA, 2, NA, 3, 2),
                                  label = 1:6)

## Each kind of pedigree the copy must handle as pedigreemm does
peds <- list(
  mrode = ped_mrode,
  ## parent-offspring and full-sib matings, a selfing, an unknown dam
  inbred = pedigreemm::pedigree(sire  = c(NA, NA, 1, 1, 3, 5, 6, 6, 7),
                                dam   = c(NA, NA, 2, 3, 4, 4, 6, NA, 8),
                                label = 1:9),
  ## character labels whose sorted order is not the pedigree order
  labels = pedigreemm::pedigree(sire  = c(NA, NA, "z", NA, "x", "y"),
                                dam   = c(NA, NA, "y", "z", "w", "w"),
                                label = c("z", "y", "x", "w", "b", "a")),
  ## recoded by build_pedigree(): parents with higher codes than offspring
  recoded = suppressWarnings(build_pedigree(1:3, data = data.frame(
    self = c(10, 20, 30, 40, 5),
    dad  = c(40,  0, 10,  0, 30),
    mum  = c(20,  0, 20,  0, 40))))
)

test_that("the relationship matrix of Mrode's example is the tabulated one (#175)", {
  A_mrode <- matrix(c(  1,   0,  1/2,  1/2,   1/2,   1/4,
                        0,   1,  1/2,    0,   1/4,   5/8,
                      1/2, 1/2,    1,  1/4,   5/8,  9/16,
                      1/2,   0,  1/4,    1,   5/8,  5/16,
                      1/2, 1/4,  5/8,  5/8,   9/8, 11/16,
                      1/4, 5/8, 9/16, 5/16, 11/16,   9/8),
                    6, 6, byrow = TRUE)
  expect_equal(tabular_A(ped_mrode), A_mrode)
  expect_equal(unname(as.matrix(pedigree_getA(ped_mrode))), A_mrode)
  ## additive_genetic() takes its structure from it
  expect_equal(unname(as.matrix(
    get_structure(additive_genetic_animal(ped_mrode, 1:6)))), A_mrode)
})

test_that("A is the tabular A, and A^-1 its inverse, for each pedigree (#175)", {
  for (ped in peds) {
    A <- pedigree_getA(ped)
    expect_equal(unname(as.matrix(A)), tabular_A(ped))
    expect_equal(unname(as.matrix(A %*% pedigree_getAInv(ped))),
                 diag(length(ped@label)))
  }
})

test_that("A and A^-1 are identical to pedigreemm's (#175)", {
  ## pedigreemm makes the deprecated coercion; keep Matrix quiet about it here
  op <- options(Matrix.warnDeprecatedCoerce = 0)
  on.exit(options(op))
  for (ped in peds) {
    expect_identical(pedigree_getA(ped), pedigreemm::getA(ped))
    expect_identical(pedigree_getAInv(ped), pedigreemm::getAInv(ped))
  }
})

test_that("genetic effects and breeding values make no deprecated Matrix coercion (#175)", {
  ## Matrix reports a deprecated coercion once per session and is silent after
  ## that. At level 1 it warns every time, so this does not depend on what
  ## ran earlier in the session.
  op <- options(Matrix.warnDeprecatedCoerce = 1)
  on.exit(options(op))

  expect_warning(additive_genetic_animal(peds$recoded, c(10, 30, 5)), NA)
  ## competition needs a grid of at least 3 x 3 (as in test-competition.R)
  dat <- data.frame(id   = 1:6,
                    sire = c(11, 11, 2, 3, 11, 3),
                    dam  = c(12, NA, 1, 12, 12, 1),
                    x    = c(1, 2, -1, 0, 0, 1),
                    y    = c(-1, 0, 0, 1, -1, 1))
  ped <- suppressWarnings(build_pedigree(1:3, data = dat))
  expect_warning(additive_genetic_competition(ped, dat[, c('x', 'y')],
                                              dat$id, decay = 2), NA)
  expect_warning(breedR.sample.BV(ped_mrode, Sigma = 1), NA)
  expect_warning(breedR.sample.BV(ped_mrode, Sigma = diag(2)), NA)
})
