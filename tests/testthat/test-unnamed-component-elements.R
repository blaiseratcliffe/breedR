#### Context: elements without a name in the genetic and spatial components (#251) ####
context("Elements without a name in the genetic and spatial components")

## remlf90() and gibbsf90() pass a component list to its checker as
## do.call(checker, c(list, list(data = ..., response = ...))), so the position
## of an element in the call is its position in the list. Each list below is
## passed the same way.
## An animal model on 6 founders, and a competition model on a full 3 x 3 grid
## of 9 founders, one record per tree, as in test-genetic-component-elements.R.
ped6 <- build_pedigree(1:3, data = data.frame(self = 1:6, sire = 0, dam = 0))
dat6 <- data.frame(self = 1:6, phe = c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1))
ped9 <- build_pedigree(1:3, data = data.frame(self = 1:9, sire = 0, dam = 0))
dat9 <- data.frame(x = rep(1:3, times = 3), y = rep(1:3, each = 3), self = 1:9,
                   b = rep(1:3, times = 3),
                   phe = c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1, -0.9, 2.0, 0.6))
xy9 <- dat9[, c('x', 'y')]

gen6 <- function(spec) do.call(check_genetic,
                               c(spec, list(data = dat6, response = dat6$phe)))
gen9 <- function(spec) do.call(check_genetic,
                               c(spec, list(data = dat9, response = dat9$phe)))
spat9 <- function(spec) do.call(check_spatial,
                                c(spec, list(data = dat9, response = dat9$phe)))
msg_of <- function(expr) tryCatch({expr; 'no error'}, error = conditionMessage)
unnamed <- function(pos, component)
  paste0(if (length(pos) > 1) 'Elements ' else 'Element ', toString(pos),
         ' of the ', component, ' component ',
         if (length(pos) > 1) 'have' else 'has',
         ' no name. Every element must be named, as in ?remlf90.')

## On main each of these lists is accepted without a message: the element
## without a name is given to the first argument that the named ones leave
## free, said above each.
test_that("check_genetic() refuses an element without a name, naming its position (#251)", {
  ## the issue's example: the 2 became competition_decay
  expect_identical(msg_of(gen9(list(model = 'competition', pedigree = ped9,
                                    id = 'self', coordinates = xy9, 2))),
                   unnamed(5, 'genetic'))
  ## the 2 became coordinates, which an animal model ignores
  expect_identical(msg_of(gen6(list(model = 'add_animal', pedigree = ped6,
                                    id = 'self', 2))),
                   unnamed(4, 'genetic'))
  ## in the middle of the list; the 2 became coordinates
  expect_identical(msg_of(gen6(list(model = 'add_animal', pedigree = ped6, 2,
                                    id = 'self', var.ini = 1))),
                   unnamed(3, 'genetic'))
  ## several, all given in one message
  expect_identical(msg_of(gen9(list(model = 'competition', pedigree = ped9,
                                    id = 'self', coord = xy9, 2, FALSE))),
                   unnamed(5:6, 'genetic'))
  ## a fully positional list, which matched the first formals in order
  expect_identical(msg_of(gen6(list('add_animal', ped6, 'self'))),
                   unnamed(1:3, 'genetic'))
})

test_that("check_spatial() refuses an element without a name, naming its position (#251)", {
  ## the knots became id, which a splines model ignores: default knots
  expect_identical(msg_of(spat9(list(model = 'splines', coordinates = xy9,
                                     c(2, 2)))),
                   unnamed(3, 'spatial'))
  ## rho became id, which an AR model ignores: the default grid of 16 rho
  expect_identical(msg_of(spat9(list(model = 'AR', coordinates = xy9,
                                     c(.9, .9)))),
                   unnamed(3, 'spatial'))
  ## the initial variance became id: the default initial variance
  expect_identical(msg_of(spat9(list(model = 'AR', coordinates = xy9,
                                     rho = c(.5, .5), 2))),
                   unnamed(4, 'spatial'))
  ## a fully positional list, which matched the first formals in order
  expect_identical(msg_of(spat9(list('blocks', xy9, 'b'))),
                   unnamed(1:3, 'spatial'))
})

## Guards that pass on main too: a list whose elements all have names is
## checked as before. The expected values are written out, not taken from a
## check.
test_that("check_genetic() and check_spatial() return a fully named list as before (#251)", {
  xy_num <- data.frame(x = c(1, 2, 3, 1, 2, 3, 1, 2, 3),
                       y = c(1, 1, 1, 2, 2, 2, 3, 3, 3))
  expect_identical(
    gen6(list(model = 'add_animal', pedigree = ped6, id = 'self', var.ini = 2)),
    structure(list(model = 'add_animal', pedigree = ped6, id = 1:6,
                   var.ini = 2, autofill = TRUE),
              var.ini.default = FALSE))
  ## coord, the documented name, still reaches coordinates by partial matching
  expect_identical(
    gen9(list(model = 'competition', pedigree = ped9, id = 'self', coord = xy9,
              competition_decay = 2, pec = list(present = TRUE, var.ini = 0.5),
              var.ini = diag(2))),
    structure(list(model = 'competition', pedigree = ped9, id = 1:9,
                   coordinates = xy_num, competition_decay = 2,
                   pec = list(present = TRUE, var.ini = 0.5),
                   var.ini = diag(2), autofill = TRUE),
              var.ini.default = FALSE))
  expect_identical(
    spat9(list(model = 'AR', coord = xy9, rho = c(.5, .5), var.ini = 2)),
    structure(list(model = 'AR', coordinates = xy_num, rho = c(.5, .5),
                   var.ini = 2, autofill = TRUE, sparse = TRUE),
              var.ini.default = FALSE))
  expect_identical(
    spat9(list(model = 'splines', coordinates = xy9, n.knots = c(3, 3),
               var.ini = 2)),
    structure(list(model = 'splines', coordinates = xy_num, n.knots = c(3, 3),
                   var.ini = 2, autofill = TRUE, sparse = TRUE),
              var.ini.default = FALSE))
  expect_identical(
    spat9(list(model = 'blocks', coordinates = xy9, id = 'b', var.ini = 2)),
    structure(list(model = 'blocks', coordinates = xy_num,
                   id = factor(c(1, 2, 3, 1, 2, 3, 1, 2, 3)),
                   var.ini = 2, autofill = TRUE, sparse = TRUE),
              var.ini.default = FALSE))
})

test_that("check_genetic() reads the elements that a caller passes on in its ... (#251)", {
  ## as the helpers of test-genetic-component-elements.R do
  fwd <- function(...)
    check_genetic(model = 'add_animal', pedigree = ped6, id = 'self',
                  data = dat6, response = dat6$phe, ...)
  expect_identical(fwd(var.ini = 2, autofill = FALSE),
                   structure(list(model = 'add_animal', pedigree = ped6,
                                  id = 1:6, autofill = FALSE, var.ini = 2),
                             var.ini.default = FALSE))
  ## the 2 became coordinates on main; its position is in the call
  expect_identical(msg_of(fwd(2)), unnamed(6, 'genetic'))
})

test_that("remlf90() and gibbsf90() refuse an element without a name before building the model (#251)", {
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        build.effects = function(...) stop('model built'),
                        .package = "breedR")
  bin <- tempfile('fake_bin_'); dir.create(bin)
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  fits <- list(
    remlf90 = function(...) remlf90(phe ~ 1, data = dat9, method = 'em', ...),
    gibbsf90 = function(...) gibbsf90(phe ~ 1, data = dat9, n_samples = 10,
                                      breedR.bin = bin, ...))
  cgen <- list(model = 'competition', pedigree = ped9, id = 'self', coord = xy9)
  agen <- list(model = 'add_animal', pedigree = ped9, id = 'self')
  ar <- list(model = 'AR', coordinates = xy9, rho = c(.5, .5))
  for (fit in fits) {
    ## on main these reach the model, with decay 2, the default initial
    ## variance and the default initial variance respectively
    expect_identical(msg_of(fit(genetic = c(cgen, list(2)))),
                     unnamed(5, 'genetic'))
    expect_identical(msg_of(fit(genetic = c(agen, list(2)))),
                     unnamed(4, 'genetic'))
    expect_identical(msg_of(fit(spatial = c(ar, list(2)))),
                     unnamed(4, 'spatial'))
    ## named, the same specifications reach the model
    expect_error(fit(genetic = c(cgen, list(competition_decay = 2))),
                 'model built')
    expect_error(fit(genetic = c(agen, list(var.ini = 2)),
                     var.ini = list(residuals = 1)), 'model built')
    expect_error(fit(spatial = c(ar, list(var.ini = 2)),
                     var.ini = list(residuals = 1)), 'model built')
  }
})
