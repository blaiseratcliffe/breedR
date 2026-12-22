context("Program and version of the backend in fit$reml$version (#212)")

## Expected values come from the raw logs: the banner line the backend printed,
## blanks squeezed, and, for the older programs, the version the fits stored in
## inst/testdata were given when they were made (AI-REMLF90 1.122, REMLF90 1.79).

banner_of <- function(out, at) gsub('\\s+', ' ', trimws(out[at]))

## The model of issue40_capped_* (helper-testdata.R: issue40_data())
version_fixture40 <- function(key, out, fixed = y ~ x, method = 'ai',
                              var.ini = list(g = 3.4)) {
  data <- issue40_data()
  mc <- call('remlf90', fixed = fixed, random = ~ g, data = quote(data))
  mf <- build.mf(mc)
  effects <- build.effects(mf, NULL, NULL, NULL, var.ini)
  suppressWarnings(parse_results(file.path(testdata, paste0(key, '.sol')),
                                 effects, mf, out, method, quote(remlf90())))
}

## The model of issue51_analytic_* (a random term on y1 only, traits =)
version_fixture51 <- function(method, out) {
  data <- data.frame(rep = factor(rep(1:6, each = 4)),
                     y1 = 10 + rep(c(-3,-2,-1,1,2,3), each = 4) + rep(c(-1,1,-1,1), 6),
                     y2 = 20 + rep(c(-2,-2,2,2), 6))
  mc <- call('remlf90', fixed = cbind(y1, y2) ~ 1, random = ~ rep, data = quote(data))
  mf <- build.mf(mc)
  effects <- build.effects(mf, NULL, NULL, NULL, list(rep = diag(c(5, 0))),
                           traits = list(rep = c(y1 = TRUE, y2 = FALSE)))
  key <- paste0('issue51_analytic_', method)
  parse_results(file.path(testdata, paste0(key, '.sol')), effects, mf, out,
                method, quote(remlf90()))
}

log_of <- function(fn) readLines(file.path(testdata, fn))


test_that("an AI-REML fit by BLUPF90+ holds the program and version of its banner (#212)", {
  out <- log_of('issue40_capped_ai.log')
  expect_identical(out[3], '     BLUPF90+ ver. 2.73')
  res <- version_fixture40('issue40_capped_ai', out)
  expect_identical(res$reml$version, banner_of(out, 3))

  out <- log_of('issue51_analytic_ai.log')
  expect_identical(banner_of(out, 3), 'BLUPF90+ ver. 2.76')
  expect_identical(version_fixture51('ai', out)$reml$version, 'BLUPF90+ ver. 2.76')
})


test_that("an EM-REML fit holds the banner, not the lines of the log that mention EM-REML (#212)", {
  out <- log_of('issue40_capped_em_mt.log')
  ## the premise: lines other than the banner mention REML
  expect_true(any(grepl('EM-REML', out, fixed = TRUE)))
  res <- version_fixture40('issue40_capped_em_mt', out, cbind(y, y2) ~ x, 'em',
                           list(g = matrix(c(3.4, .92, .92, .76), 2)))
  expect_identical(res$reml$version, banner_of(out, 3))

  out <- log_of('issue51_analytic_em.log')
  expect_identical(sum(grepl('EM-REML', out, fixed = TRUE)), 3L)
  expect_identical(version_fixture51('em', out)$reml$version, banner_of(out, 3))
})


test_that("the banners of AI-REMLF90 and REMLF90 give the version the stored fits hold (#212)", {
  ## the banner lines as those programs printed them
  ai_banner <- log_of('airemlf90_log_1.txt')[6]
  em_banner <- log_of('remlf90_log_1.txt')[3]
  expect_identical(ai_banner, '     AI-REMLF90 ver. 1.122')
  expect_identical(em_banner, '     REMLF90  ver. 1.79 by I. Misztal et al.')

  out <- log_of('issue40_capped_ai.log'); out[3] <- ai_banner
  expect_identical(version_fixture40('issue40_capped_ai', out)$reml$version,
                   load_res('ar')$reml$version)
  ## under EM the lines that mention EM-REML stay out of it
  out <- log_of('issue51_analytic_em.log'); out[3] <- em_banner
  expect_identical(version_fixture51('em', out)$reml$version,
                   load_res('spl')$reml$version)
  expect_identical(load_res('spl')$reml$version, 'REMLF90 ver. 1.79')
})


test_that("a log without a banner gives NA, and nothing else of the fit changes (#212)", {
  out <- log_of('issue40_capped_ai.log')
  with_banner <- version_fixture40('issue40_capped_ai', out)
  without <- version_fixture40('issue40_capped_ai', out[-3])
  expect_identical(without$reml$version, NA_character_)
  ## the version is the only thing read from the banner
  with_banner$reml$version <- without$reml$version <- NULL
  without$reml$output <- with_banner$reml$output
  expect_identical(without, with_banner)
})


test_that("a fit collected by breedR.qget() holds the version of the retrieved log (#212)", {
  fake_dir <- file.path(tempdir(), "breedR_qget_test_212")
  dir.create(fake_dir, showWarnings = FALSE)
  withr::defer(unlink(fake_dir, recursive = TRUE))
  file.copy(file.path(testdata, "issue40_capped_ai.log"), file.path(fake_dir, "LOG"))
  file.copy(file.path(testdata, "issue40_capped_ai.sol"), file.path(fake_dir, "solutions"))
  data <- issue40_data()
  mc <- call('remlf90', fixed = quote(y ~ x), random = quote(~ g), data = quote(data))
  mf <- build.mf(mc)
  effects <- build.effects(mf, NULL, NULL, NULL, list(g = 3.4))
  local_mocked_bindings(
    breedR.qstat = function(id) list(list(id = "1", status = "Finished", pid = "123")),
    retrieve_remote = function(rdir, dest) fake_dir,
    breedR.qdel = function(id) invisible(NULL),
    .package = 'breedR')
  fake_id <- structure(list(id = "1", effects = effects, mf = mf, method = 'ai',
                            mcout = quote(remlf90())), class = c('breedR', 'remlf90'))
  res <- suppressWarnings(suppressMessages(breedR.qget(fake_id)))
  expect_identical(res$reml$version,
                   banner_of(readLines(file.path(testdata, "issue40_capped_ai.log")), 3))
})


test_that("every stored log gives its own banner, one string (#212)", {
  ## The line each program printed its banner on: the third for BLUPF90+
  blup <- c(setdiff(list.files(testdata, '\\.log$'), 'issue265_echo_25traits.log'),
            'airemlf90_log_hetres_1.txt', 'airemlf90_log_hetres_2.txt')
  expect_gt(length(blup), 10L)
  logs <- c(structure(rep(3, length(blup)), names = blup),
            airemlf90_log_1.txt = 6, airemlf90_log_2.txt = 6,
            airemlf90_log_3.txt = 8, airemlf90_log_4.txt = 6,
            remlf90_log_1.txt = 3)
  for (fn in names(logs)) {
    out <- log_of(fn)
    ## REMLF90's banner goes on with its authors
    expect_identical(reml_version(out),
                     sub(' by .*$', '', banner_of(out, logs[[fn]])), info = fn)
  }
  ## a fragment of a log, without the banner
  expect_identical(reml_version(log_of('issue265_echo_25traits.log')), NA_character_)

  ## the stored fits: their own output gives the version they hold
  for (k in c('fixonly', 'blk', 'ar', 'spl', 'ped_ar', 'mt', 'mtcp')) {
    r <- load_res(k)
    expect_identical(reml_version(r$reml$output), r$reml$version, info = k)
  }
})
