#### Context: terms and generic elements named as a component of the model (#204) ####
context("Terms and generic elements named as a component of the model")

## remlf90() names each effect of the fit: a fixed or random term by its label,
## the components 'genetic' (with 'genetic_direct' and 'genetic_competition' in
## the competition model), 'pec' and 'spatial', and each generic element by
## its name ('genetic' and 'spatial' renamed 'generic_genetic' and
## 'generic_spatial'). fitted(), ranef(), vcov(), plot() and the default
## heritability look the effects up by these names, and an effect named
## 'genetic' is taken for the genetic component whether there is one or not
## (components$pedigree). On main every refused call below is accepted and reaches the
## backend: the fit then has two effects of one name, and the extractors stop
## with internal errors or return the other effect.
##
## The backend is never run: check_progsf90() is mocked to stop, so a call
## that is accepted ends in 'backend reached'. The independent check of each
## refusal is the same call with the variable (or element) renamed, which is
## accepted.

## 9 founders on a full 3 x 3 grid, one record per tree, as in
## test-unnamed-component-elements.R; a factor of 3 levels and a covariate
ped9 <- build_pedigree(1:3, data = data.frame(self = 1:9, sire = 0, dam = 0))
dat9 <- data.frame(x = rep(1:3, times = 3), y = rep(1:3, each = 3), self = 1:9,
                   fam = factor(rep(c('a', 'b', 'c'), 3)),
                   cov = c(0.2, 1.1, -0.4, 0.9, 1.6, -1.0, 0.3, 0.7, -0.2),
                   phe = c(0.3, -1.2, 0.8, 1.5, -0.4, 0.1, -0.9, 2.0, 0.6))
xy9 <- dat9[, c('x', 'y')]

animal9 <- list(model = 'add_animal', pedigree = ped9, id = 'self')
comp9   <- list(model = 'competition', pedigree = ped9, id = 'self',
                coordinates = xy9, pec = list(present = TRUE))
comp9_nopec <- modifyList(comp9, list(pec = FALSE))
ar9     <- list(model = 'AR', coordinates = xy9, rho = c(.5, .5))
K3 <- diag(3); dimnames(K3) <- list(c('a', 'b', 'c'), c('a', 'b', 'c'))
gen_el  <- list(incidence = model.matrix(~ 0 + fam, dat9), covariance = K3)

## The data with the variable 'fam' copied under the name nm
named <- function(nm) { d <- dat9; d[[nm]] <- d$fam; d }
## The data with the covariate 'cov' copied under the name nm
named_cov <- function(nm) { d <- dat9; d[[nm]] <- d$cov; d }

msg_of <- function(expr) tryCatch({expr; 'no error'}, error = conditionMessage)

terms_msg <- function(nm)
  paste0('Fixed or random terms cannot take the name of a component of the ',
         'model, which remlf90() gives to its effect: ',
         toString(paste0("'", nm, "'")),
         '. Rename the variable in data, and in the formula.')
generic_msg <- function(nm)
  paste0('Generic elements cannot take the name of a component of the ',
         'model, which remlf90() gives to its effect: ',
         toString(paste0("'", nm, "'")), '. Rename the element.')

test_that("a term named genetic is refused, with or without a genetic component (#204)", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  ## the issue's case A: ranef() and fitted() stopped on the missing pedigree
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ genetic,
                                  data = named('genetic'))),
                   terms_msg('genetic'))
  expect_identical(msg_of(remlf90(phe ~ genetic, data = named('genetic'))),
                   terms_msg('genetic'))
  ## case B: two effects named genetic; the default heritability was that of
  ## the random term
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ genetic,
                                  genetic = animal9, data = named('genetic'))),
                   terms_msg('genetic'))
  expect_identical(msg_of(remlf90(phe ~ genetic, genetic = animal9,
                                  data = named('genetic'))),
                   terms_msg('genetic'))
  ## the same calls with the variable renamed are accepted
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ fam, data = dat9)),
                   'backend reached')
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ fam, genetic = animal9,
                                  data = dat9)),
                   'backend reached')
  expect_identical(msg_of(remlf90(phe ~ fam, genetic = animal9, data = dat9)),
                   'backend reached')
})

## Decided in #204: a term named spatial or pec is refused always, also without
## its component, where such a fit worked on main (it is the same refusal)
test_that("a term named spatial is refused, with or without a spatial component (#204)", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  ## case C: ranef()$spatial was the factor, fitted() stopped, plot() drew the factor
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ spatial, spatial = ar9,
                                  data = named('spatial'))),
                   terms_msg('spatial'))
  ## a covariate: vcov(fit, 'spatial') and fitted() stopped
  expect_identical(msg_of(remlf90(phe ~ spatial, spatial = ar9,
                                  data = named_cov('spatial'))),
                   terms_msg('spatial'))
  ## without a spatial component (these fitted on main)
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ spatial,
                                  data = named('spatial'))),
                   terms_msg('spatial'))
  expect_identical(msg_of(remlf90(phe ~ spatial, genetic = animal9,
                                  data = named_cov('spatial'))),
                   terms_msg('spatial'))
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ fam, spatial = ar9,
                                  data = dat9)),
                   'backend reached')
  expect_identical(msg_of(remlf90(phe ~ cov, spatial = ar9, data = dat9)),
                   'backend reached')
})

test_that("a term named pec is refused, with or without a pec component (#204)", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ pec, genetic = comp9,
                                  data = named('pec'))),
                   terms_msg('pec'))
  ## without a pec component (these fitted on main)
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ pec, genetic = animal9,
                                  data = named('pec'))),
                   terms_msg('pec'))
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ pec, genetic = comp9_nopec,
                                  data = named('pec'))),
                   terms_msg('pec'))
  expect_identical(msg_of(remlf90(phe ~ pec, data = named_cov('pec'))),
                   terms_msg('pec'))
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ fam, genetic = comp9,
                                  data = dat9)),
                   'backend reached')
})

test_that("several such terms are named in one message (#204)", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  d <- named('genetic'); d$spatial <- d$fam
  expect_identical(msg_of(remlf90(phe ~ genetic, random = ~ spatial,
                                  spatial = ar9, data = d)),
                   terms_msg(c('genetic', 'spatial')))
})

test_that("a generic element named pec is refused next to a pec component (#204)", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  ## two effects named pec; fitted() stopped
  expect_identical(msg_of(remlf90(phe ~ 1, genetic = comp9, data = dat9,
                                  generic = list(pec = gen_el))),
                   generic_msg('pec'))
  expect_identical(msg_of(remlf90(phe ~ 1, genetic = comp9, data = dat9,
                                  generic = list(gpec = gen_el))),
                   'backend reached')
})

## Names that do not take the name of an effect of the model are accepted, as
## on main: a generic pec without a pec component keeps its name, generic
## genetic and spatial are renamed, and a label that only contains a reserved
## name is another name. See tests/integration/test-reserved-effect-names.R
test_that("a generic pec without a pec component, generic genetic and spatial, and factor(genetic) are accepted (#204)", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  expect_identical(msg_of(remlf90(phe ~ 1, genetic = comp9_nopec, data = dat9,
                                  generic = list(pec = gen_el))),
                   'backend reached')
  expect_identical(msg_of(remlf90(phe ~ 1, genetic = animal9, data = dat9,
                                  generic = list(pec = gen_el))),
                   'backend reached')
  ## renamed generic_genetic and generic_spatial (#231)
  expect_identical(msg_of(remlf90(phe ~ 1, genetic = animal9, spatial = ar9,
                                  data = dat9,
                                  generic = list(genetic = gen_el,
                                                 spatial = gen_el))),
                   'backend reached')
  ## a term whose label only contains the name
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ factor(genetic),
                                  genetic = animal9, data = named('genetic'))),
                   'backend reached')
})

## Decided in #204: the same check covers the members of the competition
## model, a term named as a generic element and two generic elements stored
## under one name. Each is accepted on main and fails as the issue's cases do
## (probes P7, P9 in plan/REPORT.md): P7 returns silently wrong fitted values.

test_that("terms and generic elements named as the effects of the competition model are refused (#204)", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ genetic_direct,
                                  genetic = comp9_nopec,
                                  data = named('genetic_direct'))),
                   terms_msg('genetic_direct'))
  expect_identical(msg_of(remlf90(phe ~ genetic_competition,
                                  genetic = comp9_nopec,
                                  data = named('genetic_competition'))),
                   terms_msg('genetic_competition'))
  expect_identical(msg_of(remlf90(phe ~ 1, genetic = comp9_nopec, data = dat9,
                                  generic = list(genetic_direct = gen_el))),
                   generic_msg('genetic_direct'))
  ## an animal model has no effect of these names
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ genetic_direct,
                                  genetic = animal9,
                                  data = named('genetic_direct'))),
                   'backend reached')
})

test_that("a term named as a generic element, and two generic effects of one name, are refused (#204)", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  ## fitted() used the solutions of the random term for both effects
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ fam, data = dat9,
                                  generic = list(fam = gen_el))),
                   paste0("Fixed or random terms cannot take the name of an ",
                          "element of the generic component: 'fam'. Rename ",
                          "the variable, or the element."))
  ## both stored as generic_genetic
  expect_identical(msg_of(remlf90(phe ~ 1, data = dat9,
                                  generic = list(genetic = gen_el,
                                                 generic_genetic = gen_el))),
                   paste0("The generic elements 'genetic' and 'generic_genetic' ",
                          "are both stored as 'generic_genetic'. Rename one of ",
                          "them."))
  expect_identical(msg_of(remlf90(phe ~ 1, random = ~ fam, data = dat9,
                                  generic = list(gfam = gen_el))),
                   'backend reached')
})
