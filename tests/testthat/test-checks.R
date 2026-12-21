
### Tests of functions for checking model components ###

#### Context: Checks for model components ####
context("Checks for model components")

## Model add_animal ##
set.seed(1)
dat <- data.frame(id   = 1:4,
                  sire = c(11, 11, 2, 3),
                  dam  = c(12, NA, 1, 12),
                  y    = rnorm(4),
                  z    = rnorm(4, sd = 2))
ped <- suppressWarnings(build_pedigree(1:3, data = dat))
id <- dat$id
var.ini <- 1.5

divf <- breedR.getOption('default.initial.variance')

test_that("The minimal add_animal specification checks without error and completes missing values",{
  
  ## Try alternative correct specification formats:
  animal_minimalspec <- list(
    list(model = 'add_animal',
         pedigree = ped,
         id = id),
    list(model = 'add_animal',
         pedigree = ped,
         id = 'id',
         data = dat),
    list(model = 'add_animal',
         pedigree = as.data.frame(ped)[-(1:2),],
         id = id),
    list(model = 'add',
         pedigree = ped,
         id = id)
  )

  ## Single-trait
  animal_check_input <- lapply(animal_minimalspec, c, response = list(dat$y))
  animal_checks <- 
    lapply(animal_check_input, function(x) try(do.call('check_genetic', x)))
  
  for (x in animal_checks) {
    expect_false(inherits(x, "try-error"))
    
    expect_true(setequal(names(x),
                         c('model', 'pedigree', 'id', 'var.ini', 'autofill')))
    
    ## var.ini should have been added with the default value
    ## and the attribute 'var.ini.default' set to TRUE
    expect_equal(x$var.ini, eval(divf)(dat$y, digits = 2))
    expect_true(attr(x, 'var.ini.default'))
  }

  ## Two-trait
  animal_check_input <- lapply(animal_minimalspec, c, 
                               response = list(cbind(dat$y, dat$z)))
  animal_checks <- 
    lapply(animal_check_input, function(x) try(do.call('check_genetic', x)))
  
  for (x in animal_checks) {
    expect_false(inherits(x, "try-error"))
    
    expect_true(setequal(names(x),
                         c('model', 'pedigree', 'id', 'var.ini', 'autofill')))
    
    ## var.ini should have been added with the default value
    ## and the attribute 'var.ini.default' set to TRUE
    expect_equal(x$var.ini, eval(divf)(dat[, c('y', 'z')], digits = 2))
    expect_true(attr(x, 'var.ini.default'))
  }
})

test_that("check_genetic() returns an error if missing arguments",{
  expect_error(check_genetic(pedigree = ped, id = id, var.ini = var.ini),
               'model required')
  expect_error(check_genetic(model = 'add_animal', pedigree = ped, var.ini = var.ini),
               'id required')
  expect_error(check_genetic(model = 'add_animal'), 'pedigree required')
})

test_that("check_genetic() returns an error if var.ini is inconsistent",{
  check_var <- function(x, Y = dat$y)
    check_genetic(model = 'add_animal', 
                  pedigree = ped, 
                  id = id, 
                  var.ini = x, 
                  response = Y)

  ## var.ini not of right dimension
  expect_error(check_var(1, Y = dat[, c('y', 'z')]), '2x2 matrix')
})

test_that("check_genetic() returns an error if pedigree is not of class pedigree or data.frame ",{
  expect_error(check_genetic(model = 'add_animal', 
                             pedigree = FALSE, 
                             id = id, 
                             var.ini = var.ini),
               'argument pedigree')
})

test_that("check_genetic() accepts double ids that print in scientific notation (#43)", {
  ## A pedigree already coded 1..n is not recoded, so the ids are matched
  ## against its labels directly. 100000 as a double used to be labelled
  ## "1e+05" and rejected as missing from the pedigree.
  ped_dbl <- data.frame(self = as.numeric(seq_len(1e5)), dad = 0, mum = 0)
  dat_dbl <- data.frame(id = c(1, 99999, 1e5), y = c(0.3, -1.2, 0.8))

  spec <- check_genetic(model = 'add_animal',
                        pedigree = ped_dbl,
                        id = 'id',
                        data = dat_dbl,
                        response = dat_dbl$y)

  expect_identical(spec$id, c(1L, 99999L, 100000L))
  expect_identical(spec$pedigree@label[spec$id], c('1', '99999', '100000'))
})

test_that("check_genetic() recodes a pedigree whose codes start above 1 (#50)", {
  ## The example from #43. Codes 99999..100001 are sorted and consecutive, so
  ## they went unrecoded and were then taken as positions 1..3.
  ped_df  <- data.frame(self = c(99999, 1e5, 100001),
                        dad  = c(0, 0, 99999),
                        mum  = c(0, 0, 1e5))
  ped_obj <- pedigreemm::pedigree(sire  = c(NA, NA, 99999L),
                                  dam   = c(NA, NA, 100000L),
                                  label = 99999:100001)
  dat <- data.frame(id = c(100001, 99999), y = c(0.3, -1.2))

  for (p in list(ped_df, ped_obj)) {
    spec <- suppressWarnings(check_genetic(model = 'add_animal',
                                           pedigree = p,
                                           id = 'id',
                                           data = dat,
                                           response = dat$y))
    map <- attr(spec$pedigree, 'map')
    expect_false(is.null(map))

    ## each observation sits in the column of its own animal
    aga  <- additive_genetic_animal(spec$pedigree, spec$id)
    col  <- apply(as.matrix(aga$incidence.matrix), 1, which.max)
    orig <- match(as.integer(spec$pedigree@label), map)
    expect_identical(orig[col], c(100001L, 99999L))
  }
})

test_that("check_genetic() refuses a pedigree with an animal coded 0 (#50)", {
  ## Animal 0 has no phenotype. The pedigree used to go unrecoded, and each
  ## animal's data went to the animal coded one below it, without an error.
  ped0 <- pedigreemm::pedigree(sire  = c(NA, NA, NA, 1L, 1L),
                               dam   = c(NA, NA, NA, 2L, 2L),
                               label = 0:4)
  dat0 <- data.frame(id = 1:4, y = c(0.3, -1.2, 0.8, 0.1))
  expect_error(check_genetic(model = 'add_animal',
                             pedigree = ped0,
                             id = 'id',
                             data = dat0,
                             response = dat0$y),
               'codes must be 1 or greater')
})

test_that("check_genetic() refuses data ids of 0 or below, or fractional, when the pedigree is recoded (#62)", {
  ## Codes 10..40 are recoded to 1..4. The ids used to subscript the recode
  ## map, and `[` drops a 0, takes a negative id as an exclusion and
  ## truncates a fractional one: the check then ran on other ids than those
  ## given, and passed.
  ped <- data.frame(self = c(10, 20, 30, 40),
                    dad  = c(0, 0, 10, 10),
                    mum  = c(0, 0, 20, 20))
  check_ids <- function(id, pedigree = ped)
    suppressWarnings(check_genetic(model = 'add_animal', pedigree = pedigree,
                                   id = id, response = seq_along(id)))
  msg <- 'The following individuals in id are not represented in the pedigree:\n '

  expect_error(check_ids(c(30, 40, 0)),  paste0(msg, '0'),    fixed = TRUE)
  expect_error(check_ids(c(30, 40, -5)), paste0(msg, '-5'),   fixed = TRUE)
  expect_error(check_ids(c(30, 40.5)),   paste0(msg, '40.5'), fixed = TRUE)

  ## The same id 0 given as a column of data
  dat <- data.frame(id = c(30, 40, 0), y = c(1, 2, 3))
  expect_error(suppressWarnings(check_genetic(model = 'add_animal', pedigree = ped,
                                              id = 'id', data = dat,
                                              response = dat$y)),
               paste0(msg, '0'), fixed = TRUE)

  ## Codes 1 and 3 leave a gap, so the map is c(1, NA, 2). map[c(-2, -2)] is
  ## c(1, 2): one valid code per id, which used to pass and put the two
  ## records on animals 1 and 3.
  gap <- data.frame(self = c(1, 3), dad = 0, mum = 0)
  expect_error(check_ids(c(-2, -2), pedigree = gap), paste0(msg, '-2, -2'),
               fixed = TRUE)
})

## id given as the name of a column of data: the column's type (#125) ##
ped125 <- data.frame(self = 1:6,
                     dad  = c(0, 0, 1, 1, 1, 3),
                     mum  = c(0, 0, 2, 2, 2, 4))
spec125 <- function(col, pedigree = ped125) {
  dat <- data.frame(y = seq_along(col) / 10)
  dat$id <- col
  suppressWarnings(check_genetic(model = 'add_animal', pedigree = pedigree,
                                 id = 'id', data = dat, response = dat$y))
}
## column of the incidence matrix holding each record
inc_cols125 <- function(spec)
  unname(apply(as.matrix(additive_genetic_animal(spec$pedigree,
                                                 spec$id)$incidence.matrix),
               1, function(z) which(z != 0)))

test_that("check_genetic() reads an id column by its values, whatever its type (#125)", {
  ## as.integer() on a factor gives its level codes: 2, 1, 3 here, which are
  ## the codes of other animals in the pedigree.
  expect_identical(spec125(c(5L, 3L, 6L))$id, c(5L, 3L, 6L))
  expect_identical(spec125(c(5, 3, 6))$id, c(5L, 3L, 6L))
  expect_identical(spec125(c('5', '3', '6'))$id, c(5L, 3L, 6L))
  expect_identical(spec125(factor(c(5, 3, 6)))$id, c(5L, 3L, 6L))
  expect_identical(spec125(factor(c(5, 3, 6), ordered = TRUE))$id,
                   c(5L, 3L, 6L))

  ## each record sits in the column of its own animal
  expect_identical(inc_cols125(spec125(factor(c(5, 3, 6)))), c(5L, 3L, 6L))

  ## levels in another order: the labels count, not the order
  expect_identical(spec125(factor(c(5, 3, 6), levels = c(6, 5, 3, 1, 2, 4)))$id,
                   c(5L, 3L, 6L))
})

test_that("check_genetic() reads a factor id column by its labels when the pedigree is recoded (#125)", {
  ## Codes 1, 2, 3, 7, 8, 9 are recoded. The level codes 2, 3, 1 of
  ## factor(c(8, 9, 7)) are themselves codes of the pedigree, so nothing
  ## stopped: the records went to the founders.
  ped_gap <- data.frame(self = c(1, 2, 3, 7, 8, 9),
                        dad  = c(0, 0, 0, 1, 1, 2),
                        mum  = c(0, 0, 0, 2, 3, 3))
  int <- spec125(c(8L, 9L, 7L), ped_gap)
  fac <- spec125(factor(c(8, 9, 7)), ped_gap)
  expect_identical(fac$id, c(8L, 9L, 7L))
  expect_identical(inc_cols125(fac), inc_cols125(int))

  orig <- match(as.integer(fac$pedigree@label), attr(fac$pedigree, 'map'))
  expect_identical(orig[inc_cols125(fac)], c(8L, 9L, 7L))
})

test_that("check_genetic() reads a factor id column made from doubles of 1e5 or more (#125)", {
  ## The label of 100000 as a double is "1e+05" (see #43)
  ped_dbl <- data.frame(self = as.numeric(seq_len(1e5)), dad = 0, mum = 0)
  f <- factor(c(1, 99999, 1e5))
  expect_identical(levels(f)[3], '1e+05')
  expect_identical(spec125(f, ped_dbl)$id, c(1L, 99999L, 100000L))
})

test_that("check_genetic() gives the competition model the ids of a factor column (#125)", {
  ## nine records of four animals on a full 3 x 3 grid
  dat <- data.frame(expand.grid(x = 1:3, yy = 1:3),
                    y  = c(0.3, -1.2, 0.8, 0.1, 0.5, -0.4, 0.9, -0.7, 0.2),
                    id = c(5L, 3L, 6L, 4L, 5L, 3L, 6L, 4L, 5L))
  comp125 <- function(d) {
    spec <- suppressWarnings(
      check_genetic(model = 'competition', pedigree = ped125, id = 'id',
                    coordinates = d[, c('x', 'yy')], data = d, response = d$y))
    list(id  = spec$id,
         inc = as.matrix(additive_genetic_competition(
           spec$pedigree, spec$coordinates, spec$id,
           spec$competition_decay)$incidence.matrix))
  }
  int <- comp125(dat)
  fac <- comp125(transform(dat, id = factor(id)))

  expect_identical(fac$id, dat$id)
  expect_equal(fac$inc, int$inc)
  ## record 1 (animal 5) at (1, 1) competes with records 2, 4 and 5:
  ## animals 3, 4 and 5
  expect_identical(unname(which(fac$inc[1, ] != 0)), c(3L, 4L, 5L))
})

test_that("check_genetic() refuses an id column with a value that is not a code (#125)", {
  ## A factor whose labels are not codes used to be fitted on its level codes
  expect_error(spec125(factor(c('t5', 't3', 't6'))),
               "'t5', 't3', 't6'", fixed = TRUE)
  expect_error(spec125(factor(c('t5', 't3', 't6'))),
               "variable 'id'", fixed = TRUE)

  ## A character column: the message names the value and not NA
  expect_error(spec125(c('5', 'abc', '6')), "'abc'", fixed = TRUE)
  expect_error(spec125(c('5', '', '6')), "''", fixed = TRUE)

  ## A double outside the integer range
  expect_error(spec125(c(5, 3e9, 6)), "'3e+09'", fixed = TRUE)
  expect_error(spec125(c(5, Inf, 6)), "'Inf'", fixed = TRUE)

  ## The refusal no longer comes with a warning about coercion
  dat_abc <- data.frame(y = 1:3 / 10, id = c('5', 'abc', '6'))
  expect_warning(try(check_genetic(model = 'add_animal', pedigree = ped125,
                                   id = 'id', data = dat_abc,
                                   response = dat_abc$y),
                     silent = TRUE),
                 NA)

  ## At most ten values are listed
  many <- paste0('t', 1:12)
  ped12 <- data.frame(self = 1:12, dad = 0, mum = 0)
  err <- tryCatch(spec125(many, ped12), error = conditionMessage)
  expect_true(endsWith(err, "'t9', 't10', ..."))

  ## A missing id is still reported as missing from the pedigree
  msg <- 'The following individuals in id are not represented in the pedigree:\n '
  expect_error(spec125(c(5L, NA, 6L)), paste0(msg, 'NA'), fixed = TRUE)
  expect_error(spec125(factor(c(5, NA, 6))), paste0(msg, 'NA'), fixed = TRUE)
  expect_error(spec125(addNA(factor(c(5, NA, 6)))), paste0(msg, 'NA'), fixed = TRUE)
})

## Model competition ##
coordinates <- matrix(c(1,2,-1,0,0,1,-1,1),4,2)
var.ini.mat <- matrix(c(1, -.5, -.5, 1), 2, 2)
pec<- list(a = FALSE, b = TRUE, c = FALSE)

test_that("Correctly-specified competition models runs without error",{

  ## Try alternative correct specification formats:
  comp_minimalspec <- list(
    list(model = 'competition',
         pedigree = ped,   # pedigree
         id = id,          # vector
         coordinates = coordinates,  # matrix
         pec = TRUE),     # logical spec; default var.ini
    list(model = 'competition',
         pedigree = ped,   # pedigree
         id = 'id',        # variable name with data spec
         coordinates = as.data.frame(coordinates),  # data.frame
         pec = list(var = 1),  # list spec with var.ini abbrev.
         var.ini = var.ini.mat,  # user var.ini
         data = dat),
    list(model = 'competition',
         pedigree = as.data.frame(ped)[-(1:2),],  # data.frame obs.
         id = id,          # vector
         coordinates = as.list(as.data.frame(coordinates)),  # list
         pec = list(present = TRUE, var.ini = 2),  # full spec
         var.ini = var.ini.mat), # var.ini spec
    list(model = 'comp',   # abbreviated name
         pedigree = ped,   # pedigree
         id = id,          # vector
         coordinates = coordinates,  # matrix
         pec = list(pres = TRUE))  # list spec; default var.ini
  )

  ## Single-trait
  comp_check_input <- lapply(comp_minimalspec, c, response = list(dat$y))

  comp_checks <- 
    lapply(comp_check_input, function(x) do.call('check_genetic', x))
  
  all.names <- c('model', 'pedigree', 'id', 'coordinates', 'pec',
                 'competition_decay', 'var.ini', 'autofill')
  expect_true(all(sapply(lapply(comp_checks, names), setequal, all.names)))
  
  pec.names <- lapply(lapply(comp_checks, function(x) x$pec), names)
  expect_true(all(sapply(pec.names, setequal, c('present', 'var.ini'))))

  ## var.ini should have been added with the default value
  ## in the cases where isTRUE(var.ini.default[[i]])
  ## and the attribute 'var.ini.default' set to TRUE
  expect_defvar <- eval(divf)(dat$y, dim = 2, digits = 2)
  expect_var <- list(expect_defvar, var.ini.mat, var.ini.mat, expect_defvar)
  expect_identical(lapply(comp_checks, function(x) x$var.ini),
                   expect_var)
  
  expect_var.ini.default <- c(TRUE, FALSE, FALSE, TRUE)
  expect_identical(sapply(comp_checks, attr, 'var.ini.default'),
                   expect_var.ini.default)
  

  ## Two traits
  var.ini.mat <- Matrix::bdiag(list(var.ini.mat, var.ini.mat))
  comp_minimalspec[[2]]$var.ini <- comp_minimalspec[[3]]$var.ini <- var.ini.mat
  comp_check_input <- lapply(comp_minimalspec, c,
                             response = list(dat[, c('y', 'z')]))
  comp_checks <-
    lapply(comp_check_input, function(x) do.call('check_genetic', x))
  
  all.names <- c('model', 'pedigree', 'id', 'coordinates', 'pec',
                 'competition_decay', 'var.ini', 'autofill')
  expect_true(all(sapply(lapply(comp_checks, names), setequal, all.names)))
  
  pec.names <- lapply(lapply(comp_checks, function(x) x$pec), names)
  expect_true(all(sapply(pec.names, setequal, c('present', 'var.ini'))))
  
  ## var.ini should have been added with the default value
  ## in the cases where isTRUE(var.ini.default[[i]])
  ## and the attribute 'var.ini.default' set to TRUE
  expect_defvar <- eval(divf)(dat[, c('y', 'z')], dim = 2, digits = 2)
  expect_var <- list(expect_defvar, var.ini.mat, var.ini.mat, expect_defvar)
  expect_identical(lapply(comp_checks, function(x) x$var.ini),
                   expect_var)
  
  expect_var.ini.default <- c(TRUE, FALSE, FALSE, TRUE)
  expect_identical(sapply(comp_checks, attr, 'var.ini.default'),
                   expect_var.ini.default)
  
})

test_that("check_genetic() returns an error if missing arguments",{
  expect_error(check_genetic(model = 'competition', 
                             pedigree = ped, 
                             id = id, 
                             var.ini = var.ini.mat, 
                             response = dat$y),
               'coordinates required')
})

test_that("check_genetic() returns an error if var.ini is incorrect",{
  
  ## Single trait
  expect_error(
    check_genetic(
      model = 'competition', pedigree = ped, coordinates = coordinates,
      id = id, var.ini = diag(-1,4,4), response = dat$y
    ),
    '2x2 matrix'
  )

  ## Two traits
  expect_error(
    check_genetic(
      model = 'competition', pedigree = ped, coordinates = coordinates,
      id = id, var.ini = diag(1,2,2), response = dat[, c('y', 'z')]
    ),
    '4x4 matrix'
  )
})

test_that("check_genetic() returns an error if coordinates has not exactly two columns",{
  expect_error(
    check_genetic(
      model = 'competition', pedigree = ped, id = id, var.ini = var.ini.mat
      , coordinates = matrix(c(1,4,6,8,5,2,3,1,5,2,1,1),4,3), response = dat$y
    ),
    'two dimensions admitted for coordinates'
  )
})

test_that("check_genetic() returns an error if pec is not a named list with logical elements",{
  expect_error(
    check_genetic(
      model = 'competition', 
      pedigree = ped, 
      id = id, 
      var.ini = var.ini.mat,
      coordinates = coordinates, 
      pec = list(FALSE, TRUE, TRUE),
      response = dat$y
    ),
    'pec must be a named list'
  )
  
  expect_error(
    check_genetic(
      model = 'competition', 
      pedigree = ped, 
      id = id, 
      var.ini = var.ini.mat ,
      coordinates = coordinates, 
      pec = list(a = 5, b = 'TRUE', c = TRUE), 
      response = dat$y
    ),
    'should be one of'
  )
})

test_that("check_genetic() returns an error if competition_decay is not a positive number",{
  expect_error(
    check_genetic(
      model = 'competition', pedigree = ped, id = id, var.ini = var.ini.mat, 
      coordinates = coordinates, pec = 1, competition_decay = -5, response = dat$y
    ),
    'competition_decay > 0'
  )
  
  expect_error(
    check_genetic(
      model = 'competition', pedigree = ped, id = id, var.ini = var.ini.mat, 
      coordinates = coordinates, pec = 1, competition_decay = 'test', response = dat$y
    ),
    'is.numeric\\(competition_decay\\)'
  )
})


## Spatial
var.ini <- 1.2


## Model splines ##
n.knots <- c(7,7)


test_that("Minimal correct specification of splines",{
  
  ## One trait
  spl_check <- check_spatial(model = 'splines',
                             coordinates = coordinates,
                             response = dat$y)
  
  expect_false(inherits(spl_check, "try-error"))
  
  expect_true(all(names(spl_check) %in%
                    c('model', 'coordinates', 'var.ini', 'autofill', 'sparse')))
  
  ## var.ini should have been added with the default value
  ## and the attribute 'var.ini.default' set to TRUE
  expect_equal(spl_check$var.ini, eval(divf)(dat$y, digits = 2))
  expect_true(attr(spl_check, 'var.ini.default'))
  
  ## Two traits
  spl_check <- check_spatial(model = 'splines',
                             coordinates = coordinates,
                             response = dat[, c('y', 'z')])
  
  expect_false(inherits(spl_check, "try-error"))
  
  expect_true(all(names(spl_check) %in%
                    c('model', 'coordinates', 'var.ini', 'autofill', 'sparse')))
  
  ## var.ini should have been added with the default value
  ## and the attribute 'var.ini.default' set to TRUE
  expect_equal(spl_check$var.ini, eval(divf)(dat[, c('y', 'z')], digits = 2))
  expect_true(attr(spl_check, 'var.ini.default'))
  
})

test_that("Full correct specification of splines",{
  
  ## One trait
  spl_check <- check_spatial(model = 'splines',
                             coordinates = coordinates,
                             n.knots = n.knots,
                             var.ini = var.ini,
                             response = dat$y)
  expect_false(inherits(spl_check, "try-error"))

  ## Two traits
  spl_check <- check_spatial(model = 'splines',
                             coordinates = coordinates,
                             n.knots = n.knots,
                             var.ini = diag(rep(var.ini, 2)),
                             response = dat[, c('y', 'z')])
  expect_false(inherits(spl_check, "try-error"))
})

test_that("check_spatial() errors if 'coordinates' is wrongly specified",{
  
  expect_error(check_spatial(model = 'splines',
                             n.knots = n.knots,
                             var.ini = var.ini,
                             response = dat$y),
               'coordinates required')

  expect_error(check_spatial(model = 'splines',
                             coordinates = diag(3),
                             n.knots = n.knots,
                             var.ini = var.ini,
                             response = dat$y),
               'Only two dimensions admitted for coordinates')
})

test_that("check_spatial() errors if 'n.knots' is wrongly specified",{

  expect_nk_error <- function(x) 
    eval(bquote(
      expect_error(
        check_spatial(model = 'splines', 
                      coordinates = coordinates,
                      n.knots = .(x),
                      var.ini = var.ini,
                      response = dat$y), 
        'n.knots must be a vector of two integers')
    ))
  
  expect_nk_error(c(3,3,3))
  expect_nk_error(TRUE)
  expect_nk_error(c(1.2,1.2))
  
})

test_that("check_spatial() errors if var.ini is inconsistent",{
  
  ## Single trait
  expect_error(
    check_spatial(
      model = 'splines', coordinates = coordinates,
      id = id, var.ini = diag(-1,4,4), response = dat$y
    ),
    '1x1 matrix'
  )

  ## Two traits
  expect_error(
    check_spatial(
      model = 'splines', coordinates = coordinates,
      id = id, var.ini = diag(1,4,4), response = dat[, c('y', 'z')]
    ),
    '2x2 matrix'
  )
})


## Model AR ##
rho <- c(0.3,0.3)

test_that("The AR model runs without error",{
  
  ## One trait
  ar_check <- check_spatial(model = 'AR',
                           coordinates = coordinates, 
                           rho = rho, 
                           response = dat$y)
  
  expect_false(inherits(ar_check, "try-error"))
  expect_true(all(names(ar_check) %in%
                    c('model', 'coordinates', 'rho', 'var.ini', 'autofill', 'sparse')))
  
  ## var.ini should have been added with the default value
  ## and the attribute 'var.ini.default' set to TRUE
  expect_equal(ar_check$var.ini, eval(divf)(dat$y, digits = 2))
  expect_true(attr(ar_check, 'var.ini.default'))
  
  ## Two traits
  ar_check <- check_spatial(model = 'AR',
                            coordinates = coordinates, 
                            rho = rho, 
                            response = dat[, c('y', 'z')])
  
  expect_false(inherits(ar_check, "try-error"))
  expect_true(all(names(ar_check) %in%
                    c('model', 'coordinates', 'rho', 'var.ini', 'autofill', 'sparse')))
  
  ## var.ini should have been added with the default value
  ## and the attribute 'var.ini.default' set to TRUE
  expect_equal(ar_check$var.ini, eval(divf)(dat[, c('y', 'z')], digits = 2))
  expect_true(attr(ar_check, 'var.ini.default'))
  
})

test_that("check_spatial() errors if 'coordinates' is wrongly specified",{

  expect_error(check_spatial(model = 'AR', 
                             rho = rho, 
                             var.ini = var.ini),
               'coordinates required')

  expect_error(check_spatial(model = 'AR', 
                             coordinates = diag(3),
                             rho = rho, 
                             var.ini = var.ini),
               'Only two dimensions admitted for coordinates')
})

test_that("check_spatial() errors if 'rho' is incorrectly specified",{
  
  expect_rho <- function(x, msg) {
    eval(bquote(
      expect_error(
        check_spatial(model = 'AR', 
                      coordinates = coordinates, 
                      rho = .(x), 
                      var.ini = var.ini, 
                      response = dat$y),
        msg)
    ))
  }
  
  expect_rho(c(-2,1), 'strictly between -1 and 1')
  expect_rho(matrix(c(0.5,0,1,0),2,2), 'strictly between -1 and 1')
  expect_rho(c(.1,.1,.1), 'exactly two components')
  expect_rho('test', 'be numeric')

})

test_that("check_spatial() coerces a fully-specified rho matrix so transform() works (#4)", {
  ar_check <- check_spatial(model = 'AR',
                             coordinates = coordinates,
                             rho = cbind(seq(.7, .9, .05), seq(.7, .9, .05)),
                             response = dat$y)

  ## The shape transform(spatial$rho, loglik = ...) in remlf90() needs.
  expect_true(is.data.frame(ar_check$rho))

  ## transform.default (what a bare matrix falls through to) evaluates its
  ## expression in the caller's frame and can't see a local like ans.rho;
  ## transform.data.frame evaluates it against the data itself. Reproduce
  ## remlf90()'s exact shape to prove the fix actually prevents issue #4's
  ## "object 'ans.rho' not found", not just that a class changed.
  reproduce_transform_call <- function(rho_grid) {
    ans.rho <- lapply(seq_len(nrow(rho_grid)), function(i) i * 10)
    transform(rho_grid,
              loglik = vapply(ans.rho, as.numeric, numeric(1)))
  }
  expect_error(reproduce_transform_call(ar_check$rho), NA)
})

test_that("check_spatial() accepts a bare rho vector containing NA (#42)", {
  ## Documented as exactly equivalent to omitting rho.
  full_na <- check_spatial(model = 'AR', coordinates = coordinates,
                            rho = c(NA, NA), response = dat$y)
  expect_true(is.data.frame(full_na$rho))
  expect_identical(full_na$rho,
                    build.AR.rho.grid(matrix(c(NA, NA), 1, 2)))

  ## Fixing one dimension and searching the other.
  partial_na <- check_spatial(model = 'AR', coordinates = coordinates,
                               rho = c(NA, .8), response = dat$y)
  expect_true(is.data.frame(partial_na$rho))
  expect_true(all(partial_na$rho[[2]] == .8))
  expect_setequal(unique(partial_na$rho[[1]]), breedR.getOption('ar.eval'))
})

test_that("check_spatial() keeps a fully-specified rho vector as a plain vector", {
  ## Guard, not a regression test: this already passes on main. It pins the
  ## risk that the #4/#42 fix could be simplified to always convert rho to a
  ## data.frame -- remlf90() decides between the single-fit path and the grid
  ## search path with is.null(nrow(spatial$rho)), so a plain, fully-specified
  ## rho like c(.3, .4) must come out of check_spatial() as a bare numeric
  ## vector, not a 1-row data.frame, or every ordinary AR fit would be
  ## silently rerouted through the grid-of-one path and lose cont/
  ## progress_file/remote support.
  ar_check <- check_spatial(model = 'AR',
                             coordinates = coordinates,
                             rho = c(.3, .4),
                             response = dat$y)

  expect_true(is.numeric(ar_check$rho))
  expect_null(nrow(ar_check$rho))
  expect_identical(ar_check$rho, c(.3, .4))
})

test_that("check_spatial() errors if var.ini is inconsistent",{
  
  ## Single trait
  expect_error(
    check_spatial(
      model = 'AR', coordinates = coordinates,
      id = id, var.ini = diag(-1,4,4), response = dat$y
    ),
    '1x1 matrix'
  )
  
  ## Two traits
  expect_error(
    check_spatial(
      model = 'AR', coordinates = coordinates,
      id = id, var.ini = diag(1,4,4), response = dat[, c('y', 'z')]
    ),
    '2x2 matrix'
  )
})



## Generic

x1 <- list(inc = matrix((1:12),4,3), cov = diag(3), var.ini = 6)
x2 <- list(inc = matrix((3:8),3,2), pre = diag(2), var.ini = 4)
x <- list (a = x1, b = x2)


test_that("Correct specification of individual generic elements", {

  expect_ok <- function(x, Y) {
    eval(bquote(
      expect_error(do.call('validate_generic_element',
                           c(.(x), response = list(.(Y)))),
                   NA)
    ))
  }
  
  ## Single trait
  expect_ok(x1, dat$y)
  expect_ok(x2, dat$y)
  expect_ok(x1[-3], dat$y)
  expect_ok(x2[-3], dat$y)
  
  ## Two traits
  x1$var.ini <- x2$var.ini <- diag(1,2)
  expect_ok(x1, dat[, c('y', 'z')])
  expect_ok(x2, dat[, c('y', 'z')])
  expect_ok(x1[-3], dat[, c('y', 'z')])
  expect_ok(x2[-3], dat[, c('y', 'z')])
  
})

test_that("Correct specifications of check_generic()",{
  expect_error(check_generic(x, response = dat$y), NA)
})


test_that("check_generic returns null if specification is empty",{
  expect_null(check_generic())
})

test_that("check_generic() errors if specification is wrong",{
  
  expect_error(check_generic(c(1,1)), 'be a named list')
  
  expect_error(check_generic(list(x1, x2)), 'be a named list')
  
  expect_error(check_generic(list(a = x1, b = x2, c = 5)),
               'Element c of the generic component must be a list.')
  
  expect_error(check_generic(list(a = x1, a = x2)), 'Duplicated names')
  
  expect_error(
    check_generic(list(a = list(cov = diag(3), var.ini = 6)), response = dat$y),
    'incidence required in the generic component a'
  )
  
  expect_error(
    check_generic(
      list(a = list(inc = matrix((1:12),4,3), 
                    cov = diag(3),
                    pre = diag(2))), 
      response = dat$y), 
    'one argument between covariance and precision .+ component a'
    )
  
  expect_error(
    check_generic(
      list(a = list(inc = matrix((1:12),4,3), var.ini = 6)), 
      response = dat$y
    ), 
    'one argument between covariance and precision .+ component a')

  expect_error(
    check_generic(list(a = list(inc = matrix((1:12),4,3), cov = 'test')), 
                  response = dat$y
    ),
    'covariance must be of type matrix .+ component a')
  
  expect_error(
    check_generic(
      list(a = list(inc = matrix((1:12),4,3), cov = c(1:3))), 
      response = dat$y
    ),
    'covariance must be of type matrix .+ component a')

  expect_error(
    check_generic(
      list(a = list(inc = matrix((1:12),4,3), cov = diag(5))), 
      response = dat$y
    ),
    'conformant incidence and covariance .+ component a')
})




#### Context: Check Variances ####
context('Check Variances')

test_that('validate_variance() returns TRUE for correct variance specifications', {
  expect_true(validate_variance(1))
  expect_true(validate_variance(1.5))
  expect_true(validate_variance(1000))
  expect_true(validate_variance(matrix(c(1,-.5,-.5,1), 2, 2)))
  
  ## sparse matrices
  expect_true(validate_variance(Matrix::bdiag(matrix(c(1,-.5,-.5,1), 2, 2))))
  
  ## named (possibly differently) matrices
  testM <- structure(matrix(c(1,-.5,-.5,1),2,2),
                     dimnames = list(1:2, 3:4))
  expect_true(validate_variance(testM))
})

test_that('validate_variance() stops for inconsistent values of variance', {
  expect_error(validate_variance(c(1, 1)), 'square matrix')
  expect_error(validate_variance(c(1, 1), dim = c(1,1)), 'square matrix')
  expect_error(validate_variance(c(1, 1), dim = c(1,2)), 'square matrix')

  expect_error(validate_variance(0), 'SPD matrix')
  expect_error(validate_variance(matrix(1, 2, 2)), 'SPD matrix')
  expect_error(validate_variance(-1.5, where = 'test'), 'SPD matrix')
  
  expect_error(validate_variance(1, dim = c(2,2)), '2x2 matrix')
})


test_that('validate_variance() returns informative error messages', {
  expect_error(validate_variance(-1, what = "this", where = "there"),
               'this must be a SPD matrix in the there')
})

test_that('trait selections use response order and validate names early', {
  response <- cbind(y1 = 1:6, y2 = 2:7, y3 = 3:8)
  expect_null(check_effect_traits(NULL, response))
  expect_null(check_effect_traits(list(), response))
  expect_identical(check_effect_traits(list(rep = c('y3', 'y1')), response),
                   list(rep = c(y1 = TRUE, y2 = FALSE, y3 = TRUE)))
  for (bad in list('y1', list('y1'), list(rep = 'y1', rep = 'y2'),
                   setNames(list('y1'), ''))) {
    expect_error(check_effect_traits(bad, response), 'group names')
  }
  for (bad in list(NULL, character(), c('y1', 'y1'), NA_character_, 1, '')) {
    expect_error(check_effect_traits(list(rep = bad), response),
                 'unique, nonmissing response names')
  }
  expect_error(check_effect_traits(list(rep = 'typo'), response), 'Unknown trait')
  expect_error(check_effect_traits(list(rep = 'y1'), response[, 1, drop = FALSE]),
               'multivariate response')
  colnames(response)[2] <- 'y1'
  expect_error(check_effect_traits(list(rep = 'y1'), response), 'unique, nonempty')
})

test_that('trait group names resolve formulas and canonical generic names', {
  d <- data.frame(y1 = 1:6, y2 = 2:7, rep = factor(c(1, 1, 2, 2, 3, 3)))
  data <- d
  mf <- build.mf(call('remlf90', fixed = cbind(y1, y2) ~ 1,
                      random = ~ rep, data = quote(d)))
  selected <- check_effect_traits(list(rep = 'y1'), as.matrix(model.response(mf)))
  expect_identical(check_trait_groups(selected, mf, NULL, NULL, NULL), selected)
  alltraits <- list(rep = c(y1 = TRUE, y2 = TRUE))
  expect_null(check_trait_groups(alltraits, mf, NULL, NULL, NULL))
  for (nm in c('Intercept', 'residuals', 'genetic_direct', 'pec', 'typo')) {
    expect_error(check_trait_groups(setNames(selected, nm), mf, NULL, NULL, NULL),
                 'Unknown or ambiguous random-effect group')
  }
  generic <- list(genetic = list(), spatial = list(), custom = list())
  expect_identical(random_group_names(mf, NULL, NULL, generic),
                   c('rep', 'generic_genetic', 'generic_spatial', 'custom'))
  expect_error(check_trait_groups(selected, mf, NULL, NULL, list(rep = list())),
               'ambiguous')
})

test_that('restricted covariance validation retains full coordinates', {
  active <- c(y1 = TRUE, y2 = FALSE, y3 = TRUE)
  g <- matrix(c(2, 8, .5, 8, -4, 9, .5, 9, 3), 3)
  expect_true(validate_variance(g, dimension = c(3, 3), active = active))
  expect_true(validate_variance(Matrix::Matrix(g), active = active))
  expect_equal(mask_variance(g, active), matrix(c(2, 0, .5, 0, 0, 0, .5, 0, 3), 3))
  expect_error(validate_variance(diag(2), dimension = c(3, 3), active = active),
               '3x3 matrix')
  g[1, 3] <- g[3, 1] <- 5
  expect_error(validate_variance(g, active = active), 'active covariance block')
  g <- diag(3)
  g[2, 2] <- NA_real_
  expect_error(validate_variance(g, active = active), 'finite and symmetric')
  g[2, 2] <- Inf
  expect_error(validate_variance(g, active = active), 'finite and symmetric')
  g <- diag(3); g[2, 1] <- 1
  expect_error(validate_variance(g, active = active), 'finite and symmetric')
})

test_that('all random component checkers canonicalize restricted covariance', {
  response <- cbind(y1 = 1:4, y2 = c(1, 3, 2, 5))
  active <- c(y1 = TRUE, y2 = FALSE)
  g <- diag(c(2, 0))
  ordinary <- check_var.ini(list(rep = g, residuals = diag(2)), ~ rep,
                            response, list(rep = active))
  expect_equal(ordinary$rep, g)
  animal <- check_genetic(model = 'add_animal', pedigree = ped, id = id,
                          var.ini = g, response = response,
                          trait.active = active)
  expect_equal(animal$var.ini, g)
  spatial <- check_spatial(model = 'AR', coordinates = cbind(1:4, 1:4),
                           rho = c(.5, .5), var.ini = g, response = response,
                           trait.active = active)
  expect_equal(spatial$var.ini, g)
  generic <- check_generic(list(genetic = list(incidence = diag(4),
                                               covariance = diag(4), var.ini = g)),
                            response, traits = list(generic_genetic = active))
  expect_equal(generic$genetic$var.ini, g)
  expect_false('trait.active' %in% names(generic$genetic))
  comp <- check_genetic(model = 'competition', pedigree = ped, id = id,
                        var.ini = diag(c(2, 0, 3, 0)),
                        coordinates = cbind(c(1, 1, 2, 2), c(1, 2, 1, 2)),
                        pec = list(var.ini = diag(c(0, 4))), response = response,
                        trait.active = active, pec.trait.active = !active)
  expect_equal(comp$var.ini, diag(c(2, 0, 3, 0)))
  expect_equal(comp$pec$var.ini, diag(c(0, 4)))
})

test_that('invalid trait specifications fail before checking the backend', {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  d <- data.frame(y1 = 1:6, y2 = c(1, 3, 2, 4, 6, 5), rep = factor(rep(1:3, 2)))
  expect_error(remlf90(cbind(y1, y2) ~ 1, random = ~ rep, data = d,
                       traits = list(typo = 'y1')), 'Unknown or ambiguous')
  expect_error(remlf90(cbind(y1, y2) ~ 1, random = ~ rep, data = d,
                       traits = list(rep = 'y1'),
                       var.ini = list(rep = 1, residuals = diag(2))), '2x2 matrix')
  expect_error(remlf90(cbind(y1, y2) ~ 1, random = ~ rep, data = d,
                       spatial = list(model = 'AR', coordinates = cbind(1:6, 1:6),
                                      rho = expand.grid(c(.2, .4), c(.2, .4))),
                       traits = list(rep = 'typo')), 'Unknown trait')
  local_mocked_bindings(check_genomic = function(x) x, .package = 'breedR')
  expect_error(remlf90(cbind(y1, y2) ~ 1, data = d,
                       genetic = list(model = 'add_animal',
                         pedigree = data.frame(self = 1:6, sire = 0, dam = 0),
                         id = 1:6), genomic = list(),
                       traits = list(genetic = 'y1')),
               "Trait restrictions on 'genetic' are not supported with 'genomic'")
})

test_that('default_initial_variance() works as expected', {
  
  ## One trait: always return half the phenotypic variance
  x <- runif(100)
  
  expect_equal(as.matrix(var(x)/2), default_initial_variance(x))
  expect_equal(as.matrix(var(x)/2), default_initial_variance(x, cor.trait = 0))
  expect_equal(as.matrix(var(x)/2), default_initial_variance(x, cor.effect = 0))
  
  ## One trait - 2 dimensional effect (e.g. competition)
  x <- runif(100)
  dim = 2
  default.covar <- 0.1*var(x)/2
  
  div <- default_initial_variance(x, dim = dim)
  expect_equal(rep(as.matrix(var(x)/2), dim), diag(div))
  expect_equal(default.covar, div[2,1])
  expect_equal(default.covar, div[1,2])
  
  div <- default_initial_variance(x, dim = dim, cor.effect = 0)
  expect_equal(rep(as.matrix(var(x)/2), dim), diag(div))
  expect_equal(0, div[2,1])
  
  ## 5 traits: half phenotypic variance of each trait and default covariances
  ## unless diag
  x <- matrix(runif(500), ncol=5)
  
  expect_equal(default_initial_variance(x), var(x)/2)

  expect_equal(default_initial_variance(x, cor.trait = 0),
               diag(diag(var(x)/2)))

  ## Fail at constant traits
  x[, 5] <- 123
  expect_error(default_initial_variance(x), 'Trait 5 is constant.')
  
  ## 2 traits - 2 dimensions: positive definiteness
  x <- data.frame(y=rnorm(4), z=rnorm(4, sd = 2))
  varx <- default_initial_variance(x, dim = 2)
  expect_error(validate_variance(varx), NA)
  
})


## -- default initial variances when few records observe every trait (#71) --

## Responses where the listwise (complete-record) estimate is undefined, or is
## not, for the tests below. Built in a function so that each test sets its
## own seeds.
designs_71 <- function() {
  ## Two sites, each record observed at one site only (the issue's example)
  set.seed(1)
  sites <- cbind(site1 = c(rnorm(5), rep(NA, 5)),
                 site2 = c(rep(NA, 5), rnorm(5)))
  ## t1 and t2 observed together on 8 records, t3 alone on 6 others
  t3alone <- cbind(t1 = c(1.2, .4, 2.2, 1.9, .8, 1.5, 2.8, .1, rep(NA, 6)),
                   t2 = c(3.1, 2.0, 3.9, 2.2, 2.5, 3.6, 3.3, 1.9, rep(NA, 6)),
                   t3 = c(rep(NA, 8), 5.1, 6.3, 4.4, 5.9, 7.0, 4.8))
  ## A chain: t1 with t2 on 20 records, t2 with t3 on 20 others, t1 and t3
  ## never together. The pairwise correlations are not positive definite.
  set.seed(3)
  z <- rnorm(40); a <- z + rnorm(40, sd = .3); b <- z + rnorm(40, sd = .3)
  chain <- cbind(t1 = c(a[1:20], rep(NA, 20)), t2 = c(b[1:20], z[21:40]),
                 t3 = c(rep(NA, 20), a[21:40]))
  ## A cycle of four traits, each observed with its two neighbours only
  set.seed(4)
  z <- rnorm(40)
  pairs <- rbind(c(1, 2), c(2, 3), c(3, 4), c(4, 1))[rep(1:4, each = 10), ]
  cycle <- matrix(NA, 40, 4)
  for (i in 1:40) cycle[i, pairs[i, ]] <- z[i] + rnorm(2, sd = .3)
  ## Exactly one complete record: every pair shares it
  one <- cbind(c(1, 2, 3, NA, NA), c(2, NA, NA, 4, 6))
  ## Missing completely at random, with complete records
  set.seed(2)
  mcar <- matrix(rnorm(240), 60)
  mcar[matrix(runif(240) < .3, 60)] <- NA
  list(sites = sites, t3alone = t3alone, chain = chain, cycle = cycle,
       one = one, mcar = mcar)
}

test_that('default_initial_variance() is defined without a complete record (#71)', {

  y <- designs_71()$sites
  ## the listwise estimate is undefined for this data
  expect_true(all(is.na(stats::var(y, na.rm = TRUE))))

  v <- default_initial_variance(y, dim = 1, cor.effect = 0.1, digits = 2)
  expect_error(validate_variance(v, dimension = c(2, 2)), NA)

  ## each site's own half variance, and a 0.1 correlation for the pair never
  ## observed together
  s <- apply(y, 2, stats::var, na.rm = TRUE)/2
  c12 <- 0.1*sqrt(s[[1]]*s[[2]])
  expect_equal(unname(v), signif(matrix(c(s[[1]], c12, c12, s[[2]]), 2), 2))
  expect_true(all(v[row(v) != col(v)] != 0))
})

test_that('without a complete record, correlations come from the records observing both traits (#71)', {

  y <- designs_71()$t3alone
  v <- default_initial_variance(y, digits = NULL)

  D <- diag(sqrt(apply(y, 2, stats::var, na.rm = TRUE)/2))
  r12 <- stats::cor(y[, 1], y[, 2], use = 'complete.obs')
  R <- matrix(c(1, r12, .1, r12, 1, .1, .1, .1, 1), 3)
  expect_equal(unname(v), D %*% R %*% D)
})

test_that('the pairwise default initial variance is positive definite (#71)', {

  y <- designs_71()$chain
  Rraw <- suppressWarnings(stats::cor(y, use = 'pairwise.complete.obs'))
  Rraw[is.na(Rraw)] <- .1
  ## the raw pairwise correlations are not positive definite
  expect_lt(min(eigen(Rraw, symmetric = TRUE, only.values = TRUE)$values), 0)

  v <- default_initial_variance(y, digits = NULL)
  ## variances untouched
  expect_equal(diag(v), unname(apply(y, 2, stats::var, na.rm = TRUE)/2))
  ## correlations shrunk toward zero by one common factor, just enough to
  ## leave a smallest eigenvalue of 0.05
  C <- stats::cov2cor(v)
  expect_equal(min(eigen(C, symmetric = TRUE, only.values = TRUE)$values), .05,
               tolerance = 1e-8)
  off <- row(C) != col(C)
  ratio <- C[off] / Rraw[off]
  expect_equal(ratio, rep(ratio[1], length(ratio)))
  expect_true(ratio[1] > 0 && ratio[1] < 1)
  expect_true(all(v[off] != 0))

  ## also after rounding
  v2 <- default_initial_variance(y, cor.effect = 0.1, digits = 2)
  expect_error(validate_variance(v2), NA)
})

test_that('the pairwise default initial variance expands to two-dimensional effects (#71)', {

  y <- designs_71()$sites
  v1 <- default_initial_variance(y, dim = 1, cor.effect = 0.1, digits = 2)
  v2 <- default_initial_variance(y, dim = 2, cor.effect = 0.1, digits = 2)
  expect_equal(v2, signif(kronecker(matrix(c(1, .1, .1, 1), 2), v1), 2))
  expect_error(validate_variance(v2, dimension = c(4, 4)), NA)
  expect_true(all(v2[row(v2) != col(v2)] != 0))
})

test_that('the pairwise default initial variance stops at degenerate traits (#71)', {

  expect_error(default_initial_variance(cbind(c(1, NA, NA), c(NA, 2, 3))),
               'Trait 1 has fewer than two observations.')
  expect_error(default_initial_variance(cbind(c(1, 1, NA, NA), c(NA, NA, 2, 3))),
               'Trait 1 is constant.')
})

test_that('default initial variances that work today are unchanged (#71)', {

  ## The formula before #71, restated, in the effect-major order of #252
  listwise <- function(x, d)
    signif(kronecker(matrix(0.1, d, d) + diag(1 - 0.1, d, d),
                     stats::var(as.matrix(x), na.rm = TRUE)/2), 2)

  y <- list(mcar = designs_71()$mcar,
            larix = larix[, c('LAS', 'DOS')],
            douglas = douglas[douglas$site == 's3', c('H04', 'C13')])
  expect_true(all(sapply(y, function(x) sum(stats::complete.cases(x))) >= 2))
  for (x in y) for (d in 1:2)
    expect_identical(default_initial_variance(x, dim = d, cor.effect = 0.1,
                                              digits = 2),
                     listwise(x, d))

  ## Two complete records for three traits: a finite, singular listwise
  ## estimate, from which no default is built (#297)
  x2 <- cbind(c(1, 2, 3, NA, NA), c(2, 1, NA, 4, NA), c(5, 7, NA, NA, 1))
  expect_identical(sum(stats::complete.cases(x2)), 2L)
  for (d in 1:2)
    expect_error(default_initial_variance(x2, dim = d, cor.effect = 0.1,
                                          digits = 2),
                 'Could not build the default initial variances')
})

test_that('The variance checker check.var_ini() works as expected', {

  test_response <- 1:4
  div_fun <- breedR.getOption('default.initial.variance')
  default_ini <-
    eval(div_fun)(test_response, dim = 1, cor.trait = NULL, digits = 2)

  test_list <- list(
    minimal = list(
      input = list(x = NULL, random = NULL, response = test_response),
      expect_error = NA,
      expect_output = structure(
        list(residuals = default_ini),
        var.ini.default = TRUE)
    ),
    default = list(
      input = list(x = NULL, random = ~ bl + fam, response = test_response),
      expect_error = NA,
      expect_output = structure(
        list(bl = default_ini,
             fam = default_ini,
             residuals = default_ini),
        var.ini.default = TRUE)
    ),
    full = list(
      input = list(x = list(bl = 1, fam = 2, residuals = 3),
                   random = ~ bl + fam, response = test_response),
      expect_error = NA,
      expect_output = structure(
        list(bl = 1, fam = 2, residuals = 3),
        var.ini.default = FALSE)
    ),
    missing_ranef = list(
      input = list(x = list(bl = 1, residuals = 3),
                   random = ~ bl + fam, response = test_response),
      expect_error = NULL,
      expect_output = NA
    )
  )
  
  expect_result <- function(x) {
    eval(bquote(
      expect_error(
        res <- do.call('check_var.ini', .(x$input)),
        .(x$expect_error))
    ))
    
    if (anyNA(x$expect_error)) {
      eval(bquote(
        expect_equal(res, .(x$expect_output))
      ))
    }
  }
  
  for (x in test_list) {
    expect_result(x)
  }


  ## two traits
  
})

test_that('default residual covariances are zero exactly for traits never observed together (#71)', {

  dsg <- designs_71()
  off <- function(m) row(m) != col(m)
  never <- function(y) crossprod(!is.na(y)) == 0
  s <- function(y) apply(y, 2, stats::var, na.rm = TRUE)/2

  ## (a) t3 never observed with t1 or t2
  y <- dsg$t3alone
  out <- check_var.ini(NULL, ~ bl, y)
  r <- out$residuals
  g <- out$bl
  expect_identical(r[1, 3], 0)
  expect_identical(r[2, 3], 0)
  expect_identical(r[off(r)] == 0, never(y)[off(r)])
  expect_equal(r[1, 2],
               signif(stats::cor(y[, 1], y[, 2], use = 'complete.obs') *
                        sqrt(s(y)[[1]]*s(y)[[2]]), 2))
  expect_equal(diag(r), diag(g))
  expect_true(all(g[off(g)] != 0))
  expect_error(validate_variance(r), NA)

  ## (b) the chain: only t1-t3 is never observed together; with that zero the
  ## pairwise correlations are not positive definite before shrinking
  y <- dsg$chain
  r <- check_var.ini(NULL, ~ bl, y)$residuals
  expect_identical(r[off(r)] == 0, never(y)[off(r)])
  expect_identical(r[1, 3], 0)
  expect_error(validate_variance(r), NA)
  ## the cycle: t1-t3 and t2-t4 never observed together. Setting these to 0
  ## after shrinking the correlations, rather than before, would leave a
  ## matrix that is not positive definite
  y <- dsg$cycle
  r <- check_var.ini(NULL, ~ bl, y)$residuals
  expect_identical(r[off(r)] == 0, never(y)[off(r)])
  expect_error(validate_variance(r), NA)

  ## (c) every pair observed together on some record: the residual default
  ## is the one shared by every effect
  for (y in dsg[c('mcar', 'one')]) {
    out <- check_var.ini(NULL, ~ bl, y)
    expect_identical(out$residuals, out$bl)
    expect_true(all(out$residuals[off(out$residuals)] != 0))
  }

  ## (d) two sites: a diagonal residual of the halved per-site variances,
  ## while the random term keeps the 0.1 correlation
  y <- dsg$sites
  out <- check_var.ini(NULL, ~ bl, y)
  expect_identical(out$residuals[off(out$residuals)], c(0, 0))
  expect_equal(diag(out$residuals), unname(signif(s(y), 2)))
  expect_equal(out$bl[1, 2], signif(0.1*sqrt(s(y)[[1]]*s(y)[[2]]), 2))

  ## (f) resuming: the checkpoint placeholder, as before
  out <- check_var.ini(NULL, ~ bl, y, from_checkpoint = TRUE)
  expect_identical(out$residuals, resume_placeholder_variance(y))
  expect_identical(out$bl, resume_placeholder_variance(y))
})

test_that('a user default.initial.variance function is used as given for the residual (#71)', {

  old <- breedR.getOption('default.initial.variance')
  on.exit(breedR.setOption('default.initial.variance', old), add = TRUE)
  breedR.setOption('default.initial.variance',
                   quote(function(x, ...) diag(ncol(as.matrix(x))) + 0.1))

  out <- check_var.ini(NULL, ~ bl, designs_71()$t3alone)
  expect_identical(out$residuals, out$bl)
  expect_true(all(out$residuals != 0))
})
