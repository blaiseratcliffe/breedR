### postgsf90(): a postgs_trt_eff the model has no SNP effects for (#274) ###

context("postgsf90() refuses a postgs_trt_eff without SNP effects (#274)")

## postGSf90 1.89 writes SNP effects for every trait of the fit and each effect
## of its add_animal RANDOM_GROUP, the effect it builds H for ("Modified
## relationship matrix (H) created for effect: <n>"). OPTION postgs_trt_eff
## t e restricts that to one pair ("Perform postGS only for given Trait/Effect
## combination (default all)"). For any other pair -- a trait the model does
## not have, an effect it does not have, or one of its effects other than the
## genetic one -- postGSf90 exits cleanly with only the header of snp_sol and a
## snp_pred whose trait flags are all 0, from which predf90 gives every animal
## a DGV of 0. postgsf90() checked only that postgs_trt_eff had length 2, and
## returned the 0-row snp_sol as a result.
##
## The pairs below are what postGSf90 1.89 wrote rows for, run on real fits of
## each parameter file (globulus, 300 records, 60 genotyped, 200 SNPs), every
## pair from c(0, 0) to c(ntraits + 1, neffects + 1):
##   single trait, gg + (1|bl) + animal ........ c(1, 3)
##   two traits, gg + animal ................... c(1, 2), c(2, 2)
##   competition + pec, single trait ........... c(1, 2), c(1, 3)
## Each equals the trait and effect pairs of postgsf90() without the option.
##
## The binary is mocked to do the same, so what is checked is postgsf90()'s
## decision and the parameter file postGSf90 is handed, read back from disk.

## The fits' parameter files, as remlf90() wrote them for those fits.
par_files <- list(
  single = c(
    'DATAFILE', 'data', 'NUMBER_OF_TRAITS', '1', 'NUMBER_OF_EFFECTS', '3',
    'OBSERVATION(S)', '1', 'WEIGHT(S)', '',
    'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT [EFFECT NESTED]',
    '2 14 cross ', '3 15 cross ', '4 1089 cross ',
    'RANDOM_RESIDUAL VALUES', '11',
    'RANDOM_GROUP', '2', 'RANDOM_TYPE', 'diagonal', 'FILE', '',
    '(CO)VARIANCES', '11',
    'RANDOM_GROUP', '3', 'RANDOM_TYPE', 'add_animal', 'FILE',
    'pedigree_genetic', '(CO)VARIANCES', '11',
    'OPTION sol se', 'OPTION method VCE',
    'OPTION se_covar_function Heritability G_3_3_1_1/(G_2_2_1_1+G_3_3_1_1+R_1_1)',
    'OPTION SNP_file snp.txt', 'OPTION readGimA22i'),
  two_traits = c(
    'DATAFILE', 'data', 'NUMBER_OF_TRAITS', '2', 'NUMBER_OF_EFFECTS', '2',
    'OBSERVATION(S)', '1 2', 'WEIGHT(S)', '',
    'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT [EFFECT NESTED]',
    '3 3 14 cross ', '4 4 1089 cross ',
    'RANDOM_RESIDUAL VALUES', '11 5.1', '5.1 4.7',
    'RANDOM_GROUP', '2', 'RANDOM_TYPE', 'add_animal', 'FILE',
    'pedigree_genetic', '(CO)VARIANCES', '11 5.1', '5.1 4.7',
    'OPTION sol se', 'OPTION method VCE',
    'OPTION se_covar_function Heritability:phe_X G_2_2_1_1/(G_2_2_1_1+R_1_1)',
    'OPTION se_covar_function Heritability:phe_Y G_2_2_2_2/(G_2_2_2_2+R_2_2)',
    'OPTION SNP_file snp.txt', 'OPTION readGimA22i'),
  competition = c(
    'DATAFILE', 'data', 'NUMBER_OF_TRAITS', '1', 'NUMBER_OF_EFFECTS', '18',
    'OBSERVATION(S)', '1', 'WEIGHT(S)', '',
    'EFFECTS: POSITIONS_IN_DATAFILE NUMBER_OF_LEVELS TYPE_OF_EFFECT [EFFECT NESTED]',
    '2 1 cov ', '3 1089 cross ',
    paste(4:10, 0, 'cov', 12:18, ''), '11 1089 cov 19',
    paste(20:26, 0, 'cov', 28:34, ''), '27 300 cov 35',
    'RANDOM_RESIDUAL VALUES', '11',
    'RANDOM_GROUP', '2 3', 'RANDOM_TYPE', 'add_animal', 'FILE',
    'pedigree_genetic', '(CO)VARIANCES', '11 1.1', '1.1 11',
    'RANDOM_GROUP', '18', 'RANDOM_TYPE', 'diagonal', 'FILE', '',
    '(CO)VARIANCES', '11',
    'OPTION sol se', 'OPTION method VCE',
    'OPTION SNP_file snp.txt', 'OPTION readGimA22i'))

## The trait and effect pairs postGSf90 1.89 wrote SNP rows for (above).
snp_pairs <- list(single = list(c(1, 3)),
                  two_traits = list(c(1, 2), c(2, 2)),
                  competition = list(c(1, 2), c(1, 3)))

fake_fit <- function(wd)
  structure(list(genomic = list(save_ginverse = TRUE), reml = list(dir = wd)),
            class = c('breedR', 'remlf90'))

fit_dir <- function(model) {
  wd <- breedR_workdir()
  writeLines('solutions of the fit', file.path(wd, 'solutions'))
  writeLines(par_files[[model]], file.path(wd, 'parameters'))
  wd
}

snp_header <- paste('trait effect snp chr pos snp_effect weight',
                    'variance_explained var_a_hat')

## postGSf90 1.89 as observed: SNP rows (two SNPs) for each pair it has SNP
## effects for that the OPTION postgs_trt_eff line, if any, selects; only the
## header otherwise. snp_pred carries a flag per trait, 0 where no SNP effects
## were written.
mock_postgsf90 <- function(model, env) {
  ntraits <- as.integer(par_files[[model]][4])
  function(dir, bin_path, par_name) {
    par <- readLines(file.path(dir, par_name))
    env$ran <- TRUE
    env$par <- par
    sel <- grep('^OPTION postgs_trt_eff ', par, value = TRUE)
    want <- if (length(sel))
      suppressWarnings(as.numeric(
        strsplit(sub('^OPTION postgs_trt_eff ', '', sel), ' ')[[1]]))
    pairs <- Filter(function(p) is.null(want) ||
                      (length(want) == 2 && isTRUE(all(p == want))),
                    snp_pairs[[model]])
    rows <- unlist(lapply(pairs, function(p)
      sprintf('%d %d %d 1 %d %.4f 1 0 0', p[1], p[2], 1:2, 1:2 * 100,
              p[1] + p[2] / 10 + 1:2 / 100)))
    writeLines(c(snp_header, rows), file.path(dir, 'snp_sol'))
    flags <- as.integer(seq_len(ntraits) %in%
                          vapply(pairs, `[`, 1, 1))
    writeLines(c('2 1 1 1089 0.95 0.02 0.99 1 0', paste(flags, collapse = ' ')),
               file.path(dir, 'snp_pred'))
    'postGSf90 ran'
  }
}

## postgsf90() on a fit of `model`, the binary mocked. Returns the result or
## the error, whether postGSf90 ran, and the parameter file it was handed.
call_postgs <- function(model, wd, ...) {
  env <- new.env()
  env$ran <- FALSE
  local_mocked_bindings(
    check_genomic_programs = function(...) TRUE,
    run_postgsf90 = mock_postgsf90(model, env),
    .package = 'breedR')
  out <- tryCatch(postgsf90(fake_fit(wd), ...), error = identity)
  list(out = out, ran = env$ran, par = env$par)
}

## The parameter file postGSf90 is handed, as on main (#222): the fit's, without
## the REML options and readGimA22i, with the G-inverse and GWAS options added.
## Written out here rather than taken from postgs_parameters().
expected_postgs_par <- function(model, opts) {
  par <- par_files[[model]]
  c(par[!grepl('^OPTION', par)], 'OPTION SNP_file snp.txt',
    'OPTION readGInverse', paste('OPTION', opts))
}

as_c <- function(p) paste0('c(', paste(p, collapse = ', '), ')')

## The message of an error; '' for a result (main returns one).
msg_of <- function(x) if (inherits(x, 'error')) conditionMessage(x) else ''


test_that("a postgs_trt_eff the model has no SNP effects for is refused, naming it (#274)", {

  refused <- list(
    ## a trait the model does not have
    single = list(c(2, 3), c(2, 2), c(0, 3)),
    two_traits = list(c(3, 2), c(0, 2)),
    competition = list(c(2, 2), c(2, 3)),
    ## an effect the model does not have
    single = list(c(1, 9), c(1, 4), c(1, 0)),
    two_traits = list(c(1, 3), c(2, 9)),
    competition = list(c(1, 19)),
    ## an effect of the model other than its genetic one: the fixed gg, the
    ## random bl, a competition covariate outside the RANDOM_GROUP, the pec
    single = list(c(1, 1), c(1, 2)),
    two_traits = list(c(1, 1), c(2, 1)),
    competition = list(c(1, 1), c(1, 4), c(1, 11), c(1, 18)),
    ## not a pair postGSf90 can read as one
    single = list(c(1, NA), c(1, 3.5)))

  for (i in seq_along(refused)) {
    model <- names(refused)[i]
    for (te in refused[[i]]) {
      wd <- fit_dir(model)
      got <- call_postgs(model, wd, postgs_trt_eff = te)
      unlink(wd, recursive = TRUE)
      ## On main: no error, and a snp_sol with no rows.
      expect_true(inherits(got$out, 'error'), info = paste(model, as_c(te)))
      expect_match(msg_of(got$out),
                   paste0("'postgs_trt_eff' = ", as_c(te), " names no trait"),
                   fixed = TRUE, info = paste(model, as_c(te)))
      ## refused before postGSf90 is run
      expect_false(got$ran, info = paste(model, as_c(te)))
    }
  }
})

test_that("the refusal lists the pairs the model has SNP effects for (#274)", {
  for (model in names(snp_pairs)) {
    wd <- fit_dir(model)
    got <- call_postgs(model, wd, postgs_trt_eff = c(9, 9))
    unlink(wd, recursive = TRUE)
    expect_match(msg_of(got$out),
                 paste0('c(trait, effect): ',
                        paste(vapply(snp_pairs[[model]], as_c, ''),
                              collapse = ', '), '.'),
                 fixed = TRUE, info = model)
  }
})

test_that("every pair the model has SNP effects for is accepted, with main's parameter file (#274)", {
  for (model in names(snp_pairs)) {
    for (te in snp_pairs[[model]]) {
      for (given in list(te, as.integer(te))) {
        wd <- fit_dir(model)
        got <- call_postgs(model, wd, postgs_trt_eff = given)
        unlink(wd, recursive = TRUE)
        expect_false(inherits(got$out, 'error'), info = paste(model, as_c(te)))
        expect_identical(got$par,
                         expected_postgs_par(model, c('Manhattan_plot_R',
                           paste('postgs_trt_eff', te[1], te[2]))),
                         info = paste(model, as_c(te)))
        ## the rows of that pair, and only those
        expect_identical(unique(paste(got$out$snp_sol$trait,
                                      got$out$snp_sol$effect)),
                         paste(te[1], te[2]), info = paste(model, as_c(te)))
      }
    }
  }
})

test_that("without postgs_trt_eff the parameter file is main's (#274)", {
  for (model in names(snp_pairs)) {
    wd <- fit_dir(model)
    got <- call_postgs(model, wd)
    unlink(wd, recursive = TRUE)
    expect_identical(got$par, expected_postgs_par(model, 'Manhattan_plot_R'),
                     info = model)
    expect_identical(nrow(got$out$snp_sol), 2L * length(snp_pairs[[model]]),
                     info = model)
  }
})

test_that("a refused postgs_trt_eff leaves the earlier call's SNP effects for predf90() (#274)", {
  wd <- fit_dir('single')
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  first <- call_postgs('single', wd)
  pred <- readLines(file.path(wd, 'snp_pred'))
  expect_identical(strsplit(pred[2], ' ')[[1]], '1')

  got <- call_postgs('single', wd, postgs_trt_eff = c(2, 2))
  expect_true(inherits(got$out, 'error'))
  ## On main the run went ahead and left a snp_pred flagged 0, from which
  ## predf90 gives every animal a DGV of 0.
  expect_identical(readLines(file.path(wd, 'snp_pred')), pred)
  expect_identical(nrow(utils::read.table(file.path(wd, 'snp_sol'),
                                          header = TRUE)), 2L)
})

test_that("a postGSf90 run that writes no SNP solutions is an error (#274)", {
  ## The same pair given in extra_options reaches postGSf90 unchecked.
  wd <- fit_dir('two_traits')
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)

  got <- call_postgs('two_traits', wd, extra_options = 'postgs_trt_eff 3 2')
  expect_true(got$ran)
  ## On main: a snp_sol with no rows, returned with no error.
  expect_true(inherits(got$out, 'error'))
  expect_match(msg_of(got$out), 'postGSf90 wrote no SNP solutions',
               fixed = TRUE)
  ## and nothing of that run is left for predf90() to read
  expect_false(file.exists(file.path(wd, 'snp_pred')))
  expect_false(file.exists(file.path(wd, 'snp_sol')))
})
