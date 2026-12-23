context("Ids read as codes of individuals: whole numbers only (#137)")

## A pedigree coded 1..6, which build_pedigree() leaves as it is
ped6 <- data.frame(self = 1:6,
                   dad  = c(0, 0, 1, 1, 1, 3),
                   mum  = c(0, 0, 2, 2, 2, 4))
## Codes 10..40, which build_pedigree() recodes to 1..4
ped40 <- data.frame(self = c(10, 20, 30, 40),
                    dad  = c(0, 0, 10, 10),
                    mum  = c(0, 0, 20, 20))

## id as the name of a column of data, and as a vector of codes
col_spec <- function(col, pedigree = ped6) {
  dat <- data.frame(y = seq_along(col) / 10)
  dat$id <- col
  suppressWarnings(check_genetic(model = 'add_animal', pedigree = pedigree,
                                 id = 'id', data = dat, response = dat$y))
}
vec_spec <- function(id, pedigree = ped6)
  suppressWarnings(check_genetic(model = 'add_animal', pedigree = pedigree,
                                 id = id, response = seq_along(id)))

## Original code of the individual whose incidence column holds each record
owner <- function(spec) {
  inc <- as.matrix(additive_genetic_animal(spec$pedigree,
                                           spec$id)$incidence.matrix)
  col <- unname(apply(inc, 1, function(z) which(z != 0)))
  lab <- as.integer(spec$pedigree@label)
  map <- attr(spec$pedigree, 'map')
  if (is.null(map)) lab[col] else match(lab, map)[col]
}

col_msg <- function(vals)
  paste0("The following values of the variable 'id' in the genetic component ",
         "cannot be read as codes of individuals:\n ",
         toString(paste0("'", vals, "'")))
vec_msg <- function(vals)
  paste0("The following individuals in id are not represented in the pedigree:\n ",
         vals)

test_that("an id column whose value is not a whole number is refused by name", {
  ## These were read as 5, 5, 1 and 5: the record went to individual 5 or 1
  expect_error(col_spec(c(5.7, 3, 6)), col_msg('5.7'), fixed = TRUE)
  expect_error(col_spec(c('5.7', '3', '6')), col_msg('5.7'), fixed = TRUE)
  expect_error(col_spec(factor(c(5.7, 3, 6))), col_msg('5.7'), fixed = TRUE)
  expect_error(col_spec(c(TRUE, TRUE, TRUE)), col_msg('TRUE'), fixed = TRUE)
  expect_error(col_spec(c(TRUE, FALSE, TRUE)), col_msg(c('TRUE', 'FALSE')),
               fixed = TRUE)
})

test_that("an id column whose text spells a whole number is read as that number", {
  ## Decided in #137: as before the fix. Each record in its individual's column.
  expect_identical(owner(col_spec(c('5.0', '3', '6'))), c(5L, 3L, 6L))
  expect_identical(owner(col_spec(c('05', '5', '6'))),  c(5L, 5L, 6L))
  expect_identical(owner(col_spec(c(' 5', '3', '6'))),  c(5L, 3L, 6L))
  expect_identical(owner(col_spec(c('0x5', '3', '6'))), c(5L, 3L, 6L))
  expect_identical(owner(col_spec(c('1e0', '3', '6'))), c(1L, 3L, 6L))
})

test_that("ids of 1e5 or more stay accepted as a double and as a factor (#43)", {
  ## build_pedigree() recodes 99999..100001 (#50)
  ped_big <- data.frame(self = c(99999, 1e5, 100001),
                        dad  = c(0, 0, 99999),
                        mum  = c(0, 0, 1e5))
  f <- factor(c(100001, 1e5))
  expect_identical(levels(f), c('1e+05', '100001'))
  expect_identical(owner(col_spec(c(100001, 1e5), ped_big)), c(100001L, 100000L))
  expect_identical(owner(col_spec(f, ped_big)), c(100001L, 100000L))
})

test_that("the same holds with a pedigree that build_pedigree() recodes", {
  ## 40.5 was read as 40, a tree of this pedigree
  expect_error(col_spec(c(30, 40.5), ped40), col_msg('40.5'), fixed = TRUE)
  expect_error(col_spec(c('30', '40.5'), ped40), col_msg('40.5'), fixed = TRUE)
  expect_error(col_spec(factor(c(30, 40.5)), ped40), col_msg('40.5'), fixed = TRUE)
  expect_error(col_spec(c(TRUE, TRUE), ped40), col_msg('TRUE'), fixed = TRUE)
  expect_identical(owner(col_spec(c('040', '30.0', '0x1e'), ped40)),
                   c(40L, 30L, 30L))
})

test_that("the same values given as a vector of codes are refused as before (#62)", {
  expect_error(vec_spec(c(5.7, 3, 6)), vec_msg('5.7'), fixed = TRUE)
  expect_error(vec_spec(c(30, 40.5), ped40), vec_msg('40.5'), fixed = TRUE)
  expect_error(vec_spec(c(TRUE, TRUE, TRUE)), vec_msg('TRUE, TRUE, TRUE'),
               fixed = TRUE)
  for (txt in c('5.7', '5.0', '05', ' 5', '0x5', '1e0'))
    expect_error(vec_spec(c(txt, '3', '6')), vec_msg(paste0(txt, ', 3, 6')),
                 fixed = TRUE)
  expect_identical(owner(vec_spec(c(5, 3, 6))), c(5L, 3L, 6L))
})

test_that("a fit refuses a fractional id before the backend, instead of fitting it to another tree", {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        .package = 'breedR')
  ped_g <- globulus[, c('self', 'dad', 'mum')]
  fit <- function(d)
    remlf90(phe_X ~ gg, genetic = list(model = 'add_animal',
                                      pedigree = ped_g, id = 'self'),
            data = d)
  d <- globulus[1:200, ]
  expect_identical(d$self[33], 101L)
  ## the data as recorded go on to the backend
  expect_error(fit(d), 'backend reached', fixed = TRUE)
  ## tree 101 entered as 1.01 was fitted as founder 1, which has no record
  expect_true(1L %in% as.integer(build_pedigree(1:3, data = ped_g)@label))
  expect_false(1L %in% d$self)
  d$self[33] <- 1.01
  expect_error(fit(d), "variable 'self' in the genetic component cannot be read as codes of individuals:\n '1.01'",
               fixed = TRUE)
})

## validate_prediction(): a RENUMF90 directory, as far as it reads one.
## renf90.dat holds the trait in column 1 and the animal effect (effect 2) in
## column 3; animal 5 has records 2 and 4, animal 1 has record 3.
renum_dir <- function() {
  d <- tempfile("renum_137_")
  dir.create(d)
  par <- c("DATAFILE", "renf90.dat",
           "NUMBER_OF_TRAITS", "           1",
           "NUMBER_OF_EFFECTS", "           2",
           "OBSERVATION(S)", "    1",
           "WEIGHT(S)", "",
           "EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT[EFFECT NESTED]",
           " 2         2 cross ",
           " 3         8 cross ",
           "RANDOM_RESIDUAL VALUES", "   1.0")
  writeLines(par, file.path(d, "renf90.par"))
  writeLines(c("1.5 1 4", "2.5 2 5", "3.5 1 1",
               "4.5 2 5", "5.5 1 7", "6.5 2 8"), file.path(d, "renf90.dat"))
  list(par_file = file.path(d, "renf90.par"), dir = d, par_content = par,
       md5 = renum_md5(par, d))
}

## Runs validate_prediction() with the backend replaced: returns the partial
## data it fitted and the ids it handed to validationf90(), which writes them
## to validation_ids.txt with as.character().
validate_mocked <- function(ids) {
  rn <- renum_dir()
  local_mocked_bindings(
    run_blupf90_in_dir = function(dir, ...) {
      writeLines("trait/effect level  solution", file.path(dir, "solutions"))
      'Read 6 records in .28 s,  9 nonzeroes'
    },
    validationf90 = function(..., validation_ids) list(ids = validation_ids),
    .package = 'breedR')
  out <- suppressMessages(validate_prediction(rn, validation_ids = ids))
  list(partial = readLines(file.path(rn$dir, "validation_partial", "renf90.dat")),
       ids = out$ids)
}

test_that("validate_prediction() masks the records of the animals named, and hands on their codes", {
  masked_5 <- c("1.5 1 4", "0 2 5", "3.5 1 1", "0 2 5", "5.5 1 7", "6.5 2 8")
  for (ids in list(5L, 5, '5', '05', '5.0', ' 5', factor(5))) {
    v <- validate_mocked(ids)
    what <- paste(deparse(ids), collapse = "")
    expect_identical(v$partial, masked_5, info = what)
    expect_identical(v$ids, 5L, info = what)
  }
  v <- validate_mocked(factor(c(8, 5)))
  expect_identical(v$partial, c("1.5 1 4", "0 2 5", "3.5 1 1",
                                "0 2 5", "5.5 1 7", "0 2 8"))
  expect_identical(v$ids, c(8L, 5L))
})

test_that("validate_prediction() refuses ids that are not whole numbers before any fit", {
  local_mocked_bindings(run_blupf90_in_dir = function(...) stop('backend reached'),
                        .package = 'breedR')
  msg <- function(vals)
    paste0("The following values of validation_ids cannot be read as renumbered ",
           "codes of animals:\n ", toString(paste0("'", vals, "'")))
  expect_error(validate_prediction(renum_dir(), validation_ids = c(5.7, 8)),
               msg('5.7'), fixed = TRUE)
  expect_error(validate_prediction(renum_dir(), validation_ids = '5.7'),
               msg('5.7'), fixed = TRUE)
  expect_error(validate_prediction(renum_dir(), validation_ids = TRUE),
               msg('TRUE'), fixed = TRUE)
  expect_error(validate_prediction(renum_dir(), validation_ids = c(5L, NA)),
               msg('NA'), fixed = TRUE)
  ## A file of ids, which validationf90() takes but validate_prediction() does
  ## not: it used to mask nothing and fit the full data as the training set
  ids_file <- tempfile("ids_137_")
  writeLines(c("5", "8"), ids_file)
  expect_error(validate_prediction(renum_dir(), validation_ids = ids_file),
               msg(ids_file), fixed = TRUE)
})
