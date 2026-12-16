#### Context: elements of the genetic component (#180) ####
context("Elements of the genetic component")

## An animal model on 6 founders, and a competition model on a full 3 x 3 grid
## of 9 founders, one record per tree.
ped6 <- data.frame(self = 1:6, sire = 0, dam = 0)
dat6 <- data.frame(self = 1:6, phe = c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1))
grid3 <- data.frame(x = rep(1:3, times = 3), y = rep(1:3, each = 3))
ped9 <- data.frame(self = 1:9, sire = 0, dam = 0)
dat9 <- data.frame(grid3, self = 1:9,
                   phe = c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1, -0.9, 2.0, 0.6))

animal <- function(...)
  check_genetic(model = 'add_animal', pedigree = ped6, id = 'self',
                data = dat6, response = dat6$phe, ...)
comp <- function(...)
  check_genetic(model = 'competition', pedigree = ped9, id = 'self',
                coordinates = dat9[, c('x', 'y')], pec = FALSE,
                var.ini = diag(2), data = dat9, response = dat9$phe, ...)
msg_of <- function(expr) tryCatch({expr; 'no error'}, error = conditionMessage)

hint <- " The decay of the competition weights is called 'competition_decay'."

test_that("check_genetic() refuses an unknown element, naming it (#180)", {
  expect_identical(msg_of(animal(var.inii = 2)),
                   "Unknown element in the genetic component: 'var.inii'.")
  expect_identical(msg_of(animal(Var.ini = 2)),
                   "Unknown element in the genetic component: 'Var.ini'.")
  expect_identical(msg_of(comp(competition_decy = 2)),
                   "Unknown element in the genetic component: 'competition_decy'.")
  expect_identical(msg_of(comp(PEC = TRUE)),
                   "Unknown element in the genetic component: 'PEC'.")
  expect_identical(msg_of(comp(auto_fill = FALSE)),
                   "Unknown element in the genetic component: 'auto_fill'.")
  ## a misspelt mandatory element is named, not reported as missing
  expect_identical(msg_of(check_genetic(Model = 'add_animal', pedigree = ped6,
                                        id = 1:6, response = dat6$phe)),
                   "Unknown element in the genetic component: 'Model'.")
  ## several, each once
  expect_identical(msg_of(animal(foo = 1, bar = 2, foo = 3)),
                   "Unknown elements in the genetic component: 'foo', 'bar'.")
  ## an element without a name, after every formal is taken by position
  expect_identical(
    msg_of(check_genetic('add_animal', ped6, 1:6, NULL, 1, FALSE, TRUE, 1,
                         NULL, dat6$phe, NULL, NULL, 7)),
    "Unknown element in the genetic component: an element without a name.")
})

test_that("check_genetic() refuses 'decay', saying the element is called competition_decay (#180)", {
  expect_identical(msg_of(comp(decay = 2)),
                   paste0("Unknown element in the genetic component: 'decay'.", hint))
  expect_identical(msg_of(animal(decay = 2)),
                   paste0("Unknown element in the genetic component: 'decay'.", hint))
  expect_identical(msg_of(comp(foo = 1, decay = 2)),
                   paste0("Unknown elements in the genetic component: 'foo', 'decay'.", hint))
})

test_that("check_genetic() accepts every documented element, autofill and the simulation-only elements (#180)", {
  a <- animal(var.ini = 2, autofill = FALSE)
  expect_true(setequal(names(a), c('model', 'pedigree', 'id', 'var.ini', 'autofill')))
  expect_equal(a$var.ini, 2)
  expect_false(a$autofill)
  ## coord, the documented name, reaches coordinates
  c2 <- check_genetic(model = 'competition', pedigree = ped9, id = 'self',
                      coord = dat9[, c('x', 'y')], competition_decay = 2,
                      pec = list(present = TRUE, var.ini = 0.5),
                      var.ini = diag(2), autofill = FALSE,
                      data = dat9, response = dat9$phe)
  expect_true(setequal(names(c2), c('model', 'pedigree', 'id', 'coordinates',
                                    'competition_decay', 'pec', 'var.ini',
                                    'autofill')))
  expect_equal(c2$competition_decay, 2)
  expect_equal(c2$pec, list(present = TRUE, var.ini = 0.5))
  expect_false(c2$autofill)
  ## the elements of ?simulation that breedR.sample.phenotype() passes along
  expect_error(comp(Nparents = c(5, 4), sigma2_a = diag(2),
                    check.factorial = FALSE, relations = 'half-sibs'), NA)
})

test_that("remlf90() and gibbsf90() refuse an unknown element of the genetic component before building the model (#180)", {
  local_mocked_bindings(check_progsf90 = function(...) TRUE,
                        build.effects = function(...) stop('model built'),
                        .package = "breedR")
  bin <- tempfile('fake_bin_'); dir.create(bin)
  on.exit(unlink(bin, recursive = TRUE), add = TRUE)
  file.create(file.path(bin, if (breedR.os.type() == 'windows') 'gibbsf90+.exe'
                             else 'gibbsf90+'))
  fits <- list(
    remlf90 = function(gen, ...) remlf90(phe ~ 1, genetic = gen, data = dat9,
                                         method = 'em', ...),
    gibbsf90 = function(gen, ...) gibbsf90(phe ~ 1, genetic = gen, data = dat9,
                                           n_samples = 10, breedR.bin = bin, ...))
  cgen <- list(model = 'competition', pedigree = ped9, id = 'self',
               coord = dat9[, c('x', 'y')])
  agen <- list(model = 'add_animal', pedigree = ped9, id = 'self')
  for (fit in fits) {
    expect_identical(msg_of(fit(c(cgen, decay = 2))),
                     paste0("Unknown element in the genetic component: 'decay'.", hint))
    expect_identical(msg_of(fit(c(cgen, competition_decy = 2))),
                     "Unknown element in the genetic component: 'competition_decy'.")
    expect_identical(msg_of(fit(c(agen, var.inii = 2))),
                     "Unknown element in the genetic component: 'var.inii'.")
    ## with the residual initial variance given, the element is named rather
    ## than reported as a missing initial variance
    expect_identical(msg_of(fit(c(agen, Var.ini = 2),
                                var.ini = list(residuals = 1))),
                     "Unknown element in the genetic component: 'Var.ini'.")
    ## spelt right, the same specifications reach the model
    expect_error(fit(c(cgen, list(competition_decay = 2, autofill = TRUE,
                                  pec = list(present = TRUE, var.ini = 0.5),
                                  var.ini = diag(2))),
                     var.ini = list(residuals = 1)), 'model built')
    expect_error(fit(c(agen, list(var.ini = 2)), var.ini = list(residuals = 1)),
                 'model built')
  }
})

test_that("breedR.sample.phenotype() takes the simulation-only elements and refuses an unknown one (#180)", {
  sim <- function(...) breedR.sample.phenotype(
    fixed = c(mu = 10),
    genetic = list(model = 'competition', Nparents = c(5, 5),
                   sigma2_a = matrix(c(2, -1, -1, 2), 2, 2),
                   check.factorial = FALSE, pec = 0.5, ...),
    spatial = list(model = 'AR', grid.size = c(5, 5), rho = c(.5, .5),
                   sigma2_s = 1),
    residual.variance = 1)
  set.seed(180)
  s <- sim(competition_decay = 2, relations = 'half-sibs', autofill = TRUE)
  expect_identical(nrow(s) - sum(is.na(s$Var1)), 25L)
  expect_true(all(is.na(s$sire)))
  expect_identical(msg_of(sim(decay = 2)),
                   paste0("Unknown element in the genetic component: 'decay'.", hint))
  expect_identical(msg_of(sim(competition_decy = 2)),
                   "Unknown element in the genetic component: 'competition_decy'.")
})
