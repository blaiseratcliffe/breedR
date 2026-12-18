## The names of var.ini (#131): each element is matched to a term of `random`
## or to the residual, and nothing is moved from one component to another.
## check_var.ini() is called directly, and remlf90() and gibbsf90() stop
## before the backend.

## The result for a user's var.ini: its values, unchanged, under the names of
## the components, with the flag of a user specification. Written out here
## rather than computed by the code under test.
given <- function(...) structure(list(...), var.ini.default = FALSE)
y <- c(1, 3, 2, 5, 4, 6)

test_that("the names var.ini accepted before give the same result (#131)", {
  ## exact names, unique starts, in any order
  expect_identical(check_var.ini(list(bl = 1, residuals = 5), ~ bl, y),
                   given(bl = 1, residuals = 5))
  expect_identical(check_var.ini(list(b = 1, r = 5), ~ bl, y),
                   given(bl = 1, residuals = 5))
  expect_identical(check_var.ini(list(bl = 1, resid = 5), ~ bl, y),
                   given(bl = 1, residuals = 5))
  expect_identical(check_var.ini(list(bl = 1, residual = 5), ~ bl, y),
                   given(bl = 1, residuals = 5))
  expect_identical(check_var.ini(list(res = 5, bl = 1), ~ bl, y),
                   given(residuals = 5, bl = 1))
  expect_identical(check_var.ini(list(blo = 2, bl = 1, res = 5), ~ bl + block2, y),
                   given(block2 = 2, bl = 1, residuals = 5))
  ## a term whose name is also the start of 'residuals'
  expect_identical(check_var.ini(list(res = 1, resi = 5), ~ res, y),
                   given(res = 1, residuals = 5))
  ## no random terms, named or as the one unnamed element (decided in #131)
  expect_identical(check_var.ini(list(residuals = 5), NULL, y),
                   given(residuals = 5))
  expect_identical(check_var.ini(list(5), NULL, y), given(residuals = 5))
  ## matrices of two traits
  Y <- cbind(y1 = y, y2 = rev(y))
  G <- matrix(c(2, 1, 1, 3), 2)
  R <- matrix(c(4, 1, 1, 5), 2)
  expect_identical(check_var.ini(list(rep = G, resid = R), ~ rep, Y),
                   given(rep = G, residuals = R))
})

test_that("var.ini takes the residual in any capitalisation (#131)", {
  for (nm in c('Residual', 'RESIDUALS', 'Resid', 'R')) {
    x <- structure(list(1, 5), names = c('bl', nm))
    expect_identical(check_var.ini(x, ~ bl, y), given(bl = 1, residuals = 5),
                     info = nm)
  }
  expect_identical(check_var.ini(list(Residual = 5), NULL, y),
                   given(residuals = 5))
  ## the residual and a term whose name starts with an upper case 'Res'
  expect_identical(check_var.ini(list(Res = 1, Residual = 5), ~ Res, y),
                   given(Res = 1, residuals = 5))
})

test_that("var.ini refuses an unknown name, naming it (#131)", {
  ## not moved onto the next element: the name is reported
  expect_error(check_var.ini(list(foo = 9, bl = 1, residuals = 5), ~ bl, y),
               'Unknown name in var.ini: "foo". Expected one element for each of: bl, residuals.',
               fixed = TRUE)
  expect_error(check_var.ini(list(BL = 1, residuals = 5), ~ bl, y),
               'Unknown name in var.ini: "BL"', fixed = TRUE)
  expect_error(check_var.ini(list(bl = 1, residuals = 5, bll = 2), ~ bl, y),
               'Unknown name in var.ini: "bll"', fixed = TRUE)
  ## a component other than a random term
  expect_error(check_var.ini(list(bl = 1, genetic = 2, Residual = 5), ~ bl, y),
               'Unknown name in var.ini: "genetic".*inside those components')
  ## the start of two terms, or of a term and the residual
  expect_error(check_var.ini(list(bl = 1, b = 2, residuals = 5), ~ bl + block2, y),
               '"b" (the start of bl, block2)', fixed = TRUE)
  expect_error(check_var.ini(list(re = 1, residuals = 5), ~ rep, y),
               '"re" (the start of rep, residuals)', fixed = TRUE)
  ## a name that could be the term in another case is not taken for the
  ## residual
  expect_error(check_var.ini(list(RES = 1, residuals = 5), ~ Res, y),
               'Unknown name in var.ini: "RES"', fixed = TRUE)
})

test_that("var.ini refuses two elements for one component (#131)", {
  expect_error(check_var.ini(list(bl = 1, bl = 3, residuals = 5), ~ bl, y),
               'More than one element of var.ini for bl ("bl", "bl").',
               fixed = TRUE)
  expect_error(check_var.ini(list(bl = 1, res = 5, resid = 7), ~ bl, y),
               'More than one element of var.ini for residuals ("res", "resid").',
               fixed = TRUE)
  expect_error(check_var.ini(list(residuals = 5, Residual = 7), NULL, y),
               'for residuals ("residuals", "Residual")', fixed = TRUE)
})

test_that("var.ini names the missing components (#131)", {
  expect_error(check_var.ini(list(bl = 1, residuals = 3), ~ bl + fam, y),
               'Some initial variances missing in var.ini: fam.', fixed = TRUE)
  expect_error(check_var.ini(list(Residual = 5), ~ bl, y),
               'Some initial variances missing in var.ini: bl.', fixed = TRUE)
  expect_error(check_var.ini(list(bl = 1), ~ bl + fam, y),
               'Some initial variances missing in var.ini: fam, residuals.',
               fixed = TRUE)
})

test_that("var.ini refuses a term named residuals, which it cannot tell from the residual (#131)", {
  expect_error(check_var.ini(list(residuals = 1, residuals = 5), ~ residuals, y),
               "cannot tell a term of 'random' named 'residuals'", fixed = TRUE)
  expect_error(check_var.ini(list(residuals = 1), ~ residuals, y),
               "cannot tell a term of 'random' named 'residuals'", fixed = TRUE)
})

test_that("var.ini must be named, but for its one element without random terms (#131)", {
  expect_error(check_var.ini(list(1, 5), ~ bl, y),
               'must be named after its component, and elements 1, 2 are not')
  expect_error(check_var.ini(list(1), ~ bl, y),
               'must be named after its component, and element 1 is not')
  expect_error(check_var.ini(list(bl = 1, 5), ~ bl, y),
               'must be named after its component, and element 2 is not')
  expect_error(check_var.ini(list(5, 6), NULL, y),
               'must be named after its component, and elements 1, 2 are not')
})

test_that("remlf90() matches var.ini by name, and looks up its terms by their full name (#131, #213)", {
  ## y1 and y2 share no block: blocks 1-3 have records of y1 only, 4-6 of y2
  d <- data.frame(y1 = c(1, 3, 2, 5, 4, 6, NA, NA, NA, NA, NA, NA),
                  y2 = c(NA, NA, NA, NA, NA, NA, 2, 1, 4, 3, 6, 5),
                  block = factor(rep(1:6, each = 2)),
                  fam = factor(rep(1:4, 3)))
  G <- matrix(c(2, 1, 1, 3), 2)
  F <- diag(c(2, 0))
  R <- matrix(c(4, 0, 0, 5), 2)
  built <- NULL
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        build.effects = function(mf, genetic, spatial, generic,
                                                 var.ini, traits = NULL) {
                          built <<- var.ini
                          stop('model built')
                        },
                        .package = 'breedR')
  ## partial term names, the residual as summary() names it, a mask on fam:
  ## the warning of #213 finds the covariance of the block term
  expect_warning(
    expect_error(remlf90(cbind(y1, y2) ~ 1, random = ~ block + fam, data = d,
                         traits = list(fam = 'y1'),
                         var.ini = list(bl = G, fa = F, Residual = R)),
                 'model built'),
    class = 'breedR_unestimable_covariance')
  expect_identical(built, given(block = G, fam = F, residuals = R))

  ## an unknown name stops before the backend
  built <- NULL
  expect_error(remlf90(cbind(y1, y2) ~ 1, random = ~ block + fam, data = d,
                       var.ini = list(blocks = G, fam = F, Residual = R)),
               'Unknown name in var.ini: "blocks"', fixed = TRUE)
  expect_null(built)
})

test_that("gibbsf90() matches var.ini by name (#131)", {
  d <- data.frame(y = c(1, 3, 2, 5, 4, 6), bl = factor(rep(1:3, 2)))
  ## gibbsf90() looks for its binary before anything else
  bin <- tempfile('fake_bin_'); dir.create(bin)
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  built <- NULL
  local_mocked_bindings(build.effects = function(mf, genetic, spatial, generic,
                                                 var.ini, traits = NULL) {
                          built <<- var.ini
                          stop('model built')
                        },
                        .package = 'breedR')
  expect_error(gibbsf90(y ~ 1, random = ~ bl, data = d, n_samples = 10,
                        var.ini = list(b = 1, Residual = 5), breedR.bin = bin),
               'model built')
  expect_identical(built, given(bl = 1, residuals = 5))
  expect_error(gibbsf90(y ~ 1, random = ~ bl, data = d, n_samples = 10,
                        var.ini = list(bl = 1, res = 5, resid = 7),
                        breedR.bin = bin),
               'More than one element of var.ini for residuals', fixed = TRUE)
})

test_that("var.ini agrees in number when it lists several names or positions (#131)", {
  expect_error(check_var.ini(list(foo = 9, bar = 2, bl = 1, residuals = 5), ~ bl, y),
               'Unknown names in var.ini: "foo", "bar". Expected one element',
               fixed = TRUE)
  expect_error(check_var.ini(list(1, 5), ~ bl, y),
               'and elements 1, 2 are not.', fixed = TRUE)
  expect_error(check_var.ini(list(bl = 1, 5), ~ bl, y),
               'and element 2 is not.', fixed = TRUE)
})

test_that("var.ini does not take for the residual a name that could be a generic component (#131)", {
  d <- data.frame(y = c(1, 3, 2, 5, 4, 6, 8, 7, 9),
                  bl = factor(rep(1:3, 3)))
  Z <- diag(3)[rep(1:3, each = 3), ]
  built <- NULL
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        build.effects = function(mf, genetic, spatial, generic,
                                                 var.ini, traits = NULL) {
                          built <<- var.ini
                          stop('model built')
                        },
                        .package = 'breedR')
  fit <- function(gname, vi) {
    generic <- setNames(list(list(Z, diag(3), var.ini = 2)), gname)
    remlf90(y ~ 1, random = ~ bl, data = d, generic = generic, var.ini = vi)
  }
  ## the generic's variance given at top level, and the residual left out:
  ## not sent as the residual variance
  expect_error(fit('R', list(bl = 1, R = 7)),
               'Unknown name in var.ini: "R".', fixed = TRUE)
  expect_error(fit('Res', list(bl = 1, Res = 7)),
               'Unknown name in var.ini: "Res".', fixed = TRUE)
  expect_error(fit('Res', list(bl = 1, RES = 7)),
               'Unknown name in var.ini: "RES".', fixed = TRUE)
  expect_null(built)
  ## a name longer than the generic's, so not a start of it, is still the
  ## residual
  expect_error(fit('R', list(bl = 1, Residual = 7)), 'model built')
  expect_identical(built, given(bl = 1, residuals = 7))
  built <- NULL
  expect_error(fit('R', list(bl = 1, Res = 7)), 'model built')
  expect_identical(built, given(bl = 1, residuals = 7))
  ## a lower-case start of 'residuals' is the residual, as before, whatever
  ## the generic components are named
  built <- NULL
  expect_error(fit('res', list(bl = 1, res = 7)), 'model built')
  expect_identical(built, given(bl = 1, residuals = 7))

  ## gibbsf90() passes the names of its generic components too
  bin <- tempfile('fake_bin_'); dir.create(bin)
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  built <- NULL
  expect_error(gibbsf90(y ~ 1, random = ~ bl, data = d, n_samples = 10,
                        generic = list(R = list(Z, diag(3), var.ini = 2)),
                        var.ini = list(bl = 1, R = 7), breedR.bin = bin),
               'Unknown name in var.ini: "R".', fixed = TRUE)
  expect_null(built)

  ## check_var.ini() without the names of the generic components is unchanged
  expect_identical(check_var.ini(list(bl = 1, R = 7), ~ bl, d$y),
                   given(bl = 1, residuals = 7))
  expect_error(check_var.ini(list(bl = 1, R = 7), ~ bl, d$y, generic.names = 'R'),
               'Unknown name in var.ini: "R".', fixed = TRUE)
})
