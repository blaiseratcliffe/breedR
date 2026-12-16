context("A pedigree object whose labels are not whole numbers is refused (#244)")

## The message build_pedigree() gives for a data frame (#243), naming the codes
frac_msg <- function(codes)
  paste0("Pedigree codes must be whole numbers. Codes that are not: ", codes)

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

test_that("labels 1, 2, 3.5 are refused by name, instead of fitting id 3 to the individual labelled 3.5", {
  ped <- pedigreemm::pedigree(sire = c(NA, NA, 1L), dam = c(NA, NA, 2L),
                              label = c(1, 2, 3.5))
  ## the example of the issue: id 3 is not in the pedigree
  expect_error(spec_of(ped, c(3, 1, 2)), frac_msg('3.5'), fixed = TRUE)
  ## no record on 3.5: the pedigree itself still carries a code it cannot use
  expect_error(spec_of(ped, c(1, 2)), frac_msg('3.5'), fixed = TRUE)
  ## the ids given as a vector of codes
  expect_error(check_genetic(model = 'add_animal', pedigree = ped,
                             id = c(3, 1, 2), response = 1:3),
               frac_msg('3.5'), fixed = TRUE)
})

test_that("other labels that are not whole numbers are refused the same way", {
  ## Read as integers these are 1..6, so check_pedigree() passed them on main
  ## and id 5 went to the individual labelled 5.5
  expect_error(spec_of(ped_obj(c(1:4, 5.5, 6)), 1:6), frac_msg('5.5'), fixed = TRUE)
  ## a parent with no record of its own: 6 is the child of the individual
  ## labelled 4.5
  expect_error(spec_of(ped_obj(c(1:3, 4.5, 5, 6)), c(1:3, 5, 6)),
               frac_msg('4.5'), fixed = TRUE)
  ## several, named once each and sorted
  expect_error(spec_of(ped_obj(c(1, 2.5, 3, 4.5, 5, 6)), 1:6),
               paste0(frac_msg('2.5, 4.5'), '$'))
  ## Labels check_pedigree() already failed went to build_pedigree(), which
  ## refuses them since #243; they stay refused with the same message
  expect_error(spec_of(ped_obj(c(1:4, 5.5, 7)), c(1:4, 7)),
               frac_msg('5.5'), fixed = TRUE)
  expect_error(spec_of(ped_obj(c(10, 20, 30, 40, 50.5, 60)), c(10, 60)),
               frac_msg('50.5'), fixed = TRUE)
  expect_error(spec_of(ped_obj(c(1.25, 2:6)), 2:6), frac_msg('1.25'), fixed = TRUE)
})

test_that("pedigree objects with whole labels give the same specification as before", {
  ## Expected written by hand: no recoding, record k on the k-th individual
  expected <- ped_obj(1:6)
  for (lab in list(1:6, as.numeric(1:6))) {
    spec <- spec_of(ped_obj(lab), c(6, 1, 5, 5))
    expect_identical(spec$pedigree, expected)
    expect_identical(spec$id, c(6L, 1L, 5L, 5L))
    expect_identical(pedigree_index(spec$pedigree, spec$id), c(6L, 1L, 5L, 5L))
  }
  ## Labels 10..60 are recoded to 1..6, with the map written by hand
  expect_warning(spec <- spec_of(ped_obj(1:6 * 10), c(60, 10, 50, 50)), 'recoded')
  expect_identical(attr(spec$pedigree, 'map'),
                   replace(rep(NA_integer_, 60), 1:6 * 10, 1:6))
  expect_identical(pedigree_index(spec$pedigree, spec$id), c(6L, 1L, 5L, 5L))
  ## the build_pedigree() result handed back in is used as it is
  spec2 <- spec_of(spec$pedigree, c(60, 10, 50, 50))
  expect_identical(spec2$pedigree, spec$pedigree)
})

test_that("remlf90() and gibbsf90() refuse a pedigree object with a label that is not whole before building the model", {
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
    ## the same pedigree with whole labels reaches the model
    expect_error(fit(ped_obj(1:6)), 'model built', fixed = TRUE)
    expect_error(fit(ped_obj(as.numeric(1:6))), 'model built', fixed = TRUE)
    expect_error(fit(ped_obj(c(1:4, 5.5, 6))), frac_msg('5.5'), fixed = TRUE)
  }
})

test_that("a pedigree object with whole labels fits as the same pedigree given as a data frame", {
  skip_if_no_progsf90()
  dat <- data.frame(id = rep(1:6, each = 5), y = sin(1:30))
  fit <- function(ped)
    suppressWarnings(remlf90(y ~ 1, data = dat, method = 'em',
                             genetic = list(model = 'add_animal',
                                            pedigree = ped, id = 'id')))
  ref <- fit(data.frame(self = 1:6, sire = c(0, 0, 0, 1, 1, 4),
                        dam = c(0, 0, 0, 2, 3, 5)))
  for (lab in list(1:6, as.numeric(1:6))) {
    res <- fit(ped_obj(lab))
    expect_identical(fixef(res), fixef(ref))
    expect_identical(ranef(res), ranef(ref))
    expect_identical(res$var, ref$var)
  }
})

## check_pedigree() gives codes_consecutive = FALSE for codes that are not
## whole numbers, in a pedigree object or a data frame
test_that("check_pedigree() reports codes that are not whole numbers as not consecutive", {
  all_true <- c(full_ped = TRUE, offsp_follows = TRUE, codes_sorted = TRUE,
                codes_consecutive = TRUE)
  not_consec <- replace(all_true, 'codes_consecutive', FALSE)
  ped <- pedigreemm::pedigree(sire = c(NA, NA, 1L), dam = c(NA, NA, 2L),
                              label = c(1, 2, 3.5))
  expect_identical(check_pedigree(ped), not_consec)
  expect_identical(check_pedigree(ped_obj(c(1:4, 5.5, 6))), not_consec)
  ## the same codes in a data frame
  expect_identical(check_pedigree(data.frame(self = c(1, 2, 3.5), sire = c(0, 0, 1),
                                             dam = c(0, 0, 2))), not_consec)
  ## whole codes, as integers or doubles, pass as before
  expect_identical(check_pedigree(ped_obj(1:6)), all_true)
  expect_identical(check_pedigree(ped_obj(as.numeric(1:6))), all_true)
  expect_identical(check_pedigree(data.frame(self = c(1, 2, 3), sire = c(0, 0, 1),
                                             dam = c(0, 0, 2))), all_true)
})
