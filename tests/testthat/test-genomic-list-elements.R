#### Context: elements of the genomic list (#225) ####
context("Elements of the genomic list")

## The elements of the genomic list, as ?remlf90 documents them, plus saveAscii,
## which build_genomic_options() reads without it being documented. Written out
## here, not taken from the package.
## The OPTION lines are those of preGSf90 (inst/doc/pregsf90_postgsf90_options.md)
## and are what main writes for the same lists.

d <- tempfile('genomic_elements_')
dir.create(d)
snp <- file.path(d, 'geno.txt')
map <- file.path(d, 'map.txt')
writeLines(c('1 0120', '3 1111'), snp)
writeLines(c('SNP_ID CHR POS', 'm1 1 100', 'm2 1 200', 'm3 1 300',
             'm4 1 400'), map)

ped <- data.frame(self = 1:4, sire = c(0, 0, 1, 1), dam = c(0, 0, 2, 2))
dat <- data.frame(self = 1:4, y = c(0.3, -1.2, 0.8, 1.5))

msg_of <- function(expr) tryCatch({expr; 'no error'}, error = conditionMessage)
unknown_msg <- function(x)
  paste0("Unknown element in the genomic component: '", x, "'.")

## remlf90(genomic =), stopped before the backend is checked
fit_refused <- function(genomic) {
  local_mocked_bindings(check_progsf90 = function(...) stop('backend reached'),
                        run_pregsf90_pipeline = function(...)
                          stop('pipeline reached'),
                        .package = 'breedR')
  msg_of(remlf90(y ~ 1,
                 genetic = list(model = 'add_animal', pedigree = ped,
                                id = 'self'),
                 genomic = genomic, data = dat))
}

## remlf90(genomic =) up to the preGSf90 pipeline: what reaches it
fit_reaching_pipeline <- function(genomic) {
  got <- new.env()
  local_mocked_bindings(
    check_progsf90 = function(...) TRUE,
    run_pregsf90_pipeline = function(genomic, genomic_opts, pf90, tmpdir,
                                     breedR.bin, pedigree = NULL) {
      got$genomic <- genomic
      got$opts <- genomic_opts
      unlink(tmpdir, recursive = TRUE)
      stop('pipeline reached')
    }, .package = 'breedR')
  got$error <- msg_of(remlf90(y ~ 1,
                              genetic = list(model = 'add_animal',
                                             pedigree = ped, id = 'self'),
                              genomic = genomic, data = dat))
  as.list(got)
}

## Misspelt elements, each next to the element it was meant to be. Every one
## was ignored without a message on main, or (snp_file) reported as missing.
misspelt <- list(
  snpfile = list(snpfile = snp),
  map = list(snp_file = snp, map = map),
  whichg = list(snp_file = snp, whichg = 2),
  tunedg = list(snp_file = snp, tunedg = 9),
  alphabeta = list(snp_file = snp, alphabeta = c(0.9, 0.1)),
  MinFreq = list(snp_file = snp, MinFreq = 0.01),
  call_rate = list(snp_file = snp, call_rate = 0.8),
  callrate_anim = list(snp_file = snp, callrate_anim = 0.8),
  verifyParentage = list(snp_file = snp, verifyParentage = 0),
  saveg = list(snp_file = snp, saveg = TRUE),
  saveA2 = list(snp_file = snp, saveA2 = TRUE),
  save_ascii = list(snp_file = snp, save_ascii = TRUE),
  saveginverse = list(snp_file = snp, saveginverse = TRUE),
  extra_option = list(snp_file = snp, extra_option = 'thrStopCorAG -1'))

## Names that extend an element's name. `$` read each as that element on main
## (whichGx = 3 gave whichG 3; saveGInverse = TRUE wrote saveG, the G matrix,
## and not the G-inverse), or, for minfreq, callrate and callrateAnim, stopped
## saying the element was not a number.
extended <- list(
  snp_files = list(snp_files = snp),
  map_files = list(snp_file = snp, map_files = map),
  whichGx = list(snp_file = snp, whichGx = 3),
  tunedG2 = list(snp_file = snp, tunedG2 = 9),
  AlphaBetas = list(snp_file = snp, AlphaBetas = c(0.9, 0.1)),
  minfreqX = list(snp_file = snp, minfreqX = 0.01),
  callrateX = list(snp_file = snp, callrateX = 0.8),
  callrateAnimX = list(snp_file = snp, callrateAnimX = 0.8),
  verify_parentage0 = list(snp_file = snp, verify_parentage0 = 0),
  saveGInverse = list(snp_file = snp, saveGInverse = TRUE),
  saveA22x = list(snp_file = snp, saveA22x = TRUE),
  saveAsciiX = list(snp_file = snp, saveAsciiX = TRUE),
  save_ginverse2 = list(snp_file = snp, save_ginverse2 = TRUE),
  extra_options2 = list(snp_file = snp, extra_options2 = 'thrStopCorAG -1'))

test_that("check_genomic() refuses a misspelt element, naming it (#225)", {
  for (bad in names(misspelt))
    expect_identical(msg_of(check_genomic(misspelt[[bad]])), unknown_msg(bad),
                     info = bad)
})

test_that("check_genomic() refuses a name that extends an element's name (#225)", {
  for (bad in names(extended))
    expect_identical(msg_of(check_genomic(extended[[bad]])), unknown_msg(bad),
                     info = bad)
  ## next to the element itself, where `$` read the element and ignored it
  expect_identical(msg_of(check_genomic(list(snp_file = snp, whichG = 2,
                                             whichGx = 3))),
                   unknown_msg('whichGx'))
})

test_that("check_genomic() names every unknown element once (#225)", {
  expect_identical(
    msg_of(check_genomic(list(snp_file = snp, whichg = 2, tunedg = 9,
                              MinFreq = 0.01, map = map, whichg = 3))),
    paste0("Unknown elements in the genomic component: ",
           "'whichg', 'tunedg', 'MinFreq', 'map'."))
})

test_that("check_genomic() refuses an element without a name, giving its position (#225, #251)", {
  expect_identical(msg_of(check_genomic(list(snp_file = snp, 2))),
                   paste("Element 2 of the genomic component has no name.",
                         "Every element must be named, as in ?remlf90."))
  expect_identical(msg_of(check_genomic(list(snp, 2, whichG = 3))),
                   paste("Elements 1, 2 of the genomic component have no name.",
                         "Every element must be named, as in ?remlf90."))
})

test_that("check_genomic() refuses an element given more than once, naming it (#225)", {
  ## `$` read the first and ignored the others: main built G with whichG 2
  expect_identical(msg_of(check_genomic(list(snp_file = snp, whichG = 2,
                                             whichG = 3))),
                   paste("Element 'whichG' is given more than once in the",
                         "genomic component."))
  expect_identical(msg_of(check_genomic(list(snp_file = snp, whichG = 2,
                                             tunedG = 1, whichG = 3,
                                             tunedG = 4, whichG = 1))),
                   paste("Elements 'whichG', 'tunedG' are given more than once",
                         "in the genomic component."))
  expect_identical(msg_of(check_genomic(list(snp_file = snp, snp_file = map))),
                   paste("Element 'snp_file' is given more than once in the",
                         "genomic component."))
})

test_that("remlf90() refuses a misspelt or extended element of genomic before the backend (#225)", {
  for (bad in names(misspelt))
    expect_identical(fit_refused(misspelt[[bad]]), unknown_msg(bad),
                     info = bad)
  for (bad in names(extended))
    expect_identical(fit_refused(extended[[bad]]), unknown_msg(bad),
                     info = bad)
  expect_identical(fit_refused(list(snp_file = snp, 2)),
                   paste("Element 2 of the genomic component has no name.",
                         "Every element must be named, as in ?remlf90."))
  expect_identical(fit_refused(list(snp_file = snp, whichG = 2, whichG = 3)),
                   paste("Element 'whichG' is given more than once in the",
                         "genomic component."))
})

test_that("gibbsf90() refuses a misspelt element of genomic before the pipeline (#225)", {
  bin <- file.path(d, 'bin')
  dir.create(bin, showWarnings = FALSE)
  file.create(file.path(bin, grep('gibbsf90+', genomic_program_files(),
                                  value = TRUE, fixed = TRUE)))
  local_mocked_bindings(run_pregsf90_pipeline = function(...)
                          stop('pipeline reached'),
                        .package = 'breedR')
  expect_identical(
    msg_of(gibbsf90(y ~ 1,
                    genetic = list(model = 'add_animal', pedigree = ped,
                                   id = 'self'),
                    genomic = list(snp_file = snp, whichg = 2), data = dat,
                    breedR.bin = bin, n_samples = 10L)),
    unknown_msg('whichg'))
})

## Every element given alone at a value other than its default, and all of them
## together, with the OPTION lines main writes for each.
defaults <- c('whichG 1', 'tunedG 2', 'AlphaBeta 0.95 0.05', 'minfreq 0.05',
              'callrate 0.9', 'callrateAnim 0.9', 'verify_parentage 3')
legit <- list(
  list(input = list(snp_file = snp),
       opts = c('SNP_file geno.txt', defaults)),
  list(input = list(snp_file = snp, map_file = map),
       opts = c('SNP_file geno.txt', 'map_file map.txt', defaults)),
  list(input = list(snp_file = snp, whichG = 3),
       opts = c('SNP_file geno.txt', 'whichG 3', defaults[-1])),
  list(input = list(snp_file = snp, tunedG = 9),
       opts = c('SNP_file geno.txt', 'whichG 1', 'tunedG 9', defaults[-(1:2)])),
  list(input = list(snp_file = snp, AlphaBeta = c(0.9, 0.1)),
       opts = c('SNP_file geno.txt', 'whichG 1', 'tunedG 2', 'AlphaBeta 0.9 0.1',
                defaults[-(1:3)])),
  list(input = list(snp_file = snp, minfreq = 0.01),
       opts = c('SNP_file geno.txt', defaults[1:3], 'minfreq 0.01',
                defaults[5:7])),
  list(input = list(snp_file = snp, callrate = 0.8),
       opts = c('SNP_file geno.txt', defaults[1:4], 'callrate 0.8',
                defaults[6:7])),
  list(input = list(snp_file = snp, verify_parentage = 0),
       opts = c('SNP_file geno.txt', defaults[1:6], 'verify_parentage 0')),
  list(input = list(snp_file = snp, saveG = TRUE),
       opts = c('SNP_file geno.txt', defaults, 'saveG')),
  list(input = list(snp_file = snp, saveA22 = TRUE),
       opts = c('SNP_file geno.txt', defaults, 'saveA22')),
  list(input = list(snp_file = snp, saveAscii = TRUE),
       opts = c('SNP_file geno.txt', defaults, 'saveAscii')),
  list(input = list(snp_file = snp, save_ginverse = TRUE),
       opts = c('SNP_file geno.txt', defaults, 'saveGInverse')),
  list(input = list(snp_file = snp, extra_options = 'thrStopCorAG -1'),
       opts = c('SNP_file geno.txt', defaults, 'thrStopCorAG -1')),
  ## an element given as NULL takes its default, as on main
  list(input = list(snp_file = snp, whichG = NULL),
       opts = c('SNP_file geno.txt', defaults)),
  list(input = list(snp_file = snp, map_file = map, whichG = 2, tunedG = 4,
                    AlphaBeta = c(0.9, 0.1), minfreq = 0.01, callrate = 0.8,
                    callrateAnim = 0.7, verify_parentage = 1, saveG = TRUE,
                    saveA22 = TRUE, saveAscii = TRUE, save_ginverse = TRUE,
                    extra_options = 'thrStopCorAG -1'),
       opts = c('SNP_file geno.txt', 'map_file map.txt', 'whichG 2',
                'tunedG 4', 'AlphaBeta 0.9 0.1', 'minfreq 0.01',
                'callrate 0.8', 'callrateAnim 0.7', 'verify_parentage 1',
                'saveG', 'saveA22', 'saveGInverse', 'saveAscii',
                'thrStopCorAG -1')))

test_that("check_genomic() accepts every element and writes the options main writes (#225)", {
  for (i in seq_along(legit)) {
    g <- check_genomic(legit[[i]]$input)
    expect_identical(build_genomic_options(g), legit[[i]]$opts, info = i)
    expect_identical(g$snp_file, snp, info = i)
    expect_identical(g$map_file, legit[[i]]$input$map_file, info = i)
    expect_identical(g$save_ginverse,
                     isTRUE(legit[[i]]$input$save_ginverse), info = i)
  }
})

test_that("remlf90() passes every element on to the preGSf90 pipeline as main does (#225)", {
  for (i in seq_along(legit)) {
    got <- fit_reaching_pipeline(legit[[i]]$input)
    expect_identical(got$error, 'pipeline reached', info = i)
    expect_identical(got$opts, legit[[i]]$opts, info = i)
    ## what run_pregsf90_pipeline() and remlf90() read from the list
    expect_identical(got$genomic$snp_file, snp, info = i)
    expect_identical(got$genomic$map_file, legit[[i]]$input$map_file, info = i)
    expect_identical(isTRUE(got$genomic$save_ginverse),
                     isTRUE(legit[[i]]$input$save_ginverse), info = i)
  }
})

test_that("a callrateAnim given alone is not read as callrate (#225)", {
  ## `$` matched genomic$callrate to callrateAnim, so no default was set and
  ## main stopped with "'genomic$callrate' must be a single number between 0
  ## and 1." The animal call rate is 0.8; the SNP call rate keeps its default.
  opts <- c('SNP_file geno.txt', defaults[1:5], 'callrateAnim 0.8',
            defaults[7])
  expect_identical(
    tryCatch(build_genomic_options(check_genomic(list(snp_file = snp,
                                                      callrateAnim = 0.8))),
             error = conditionMessage),
    opts)
  got <- fit_reaching_pipeline(list(snp_file = snp, callrateAnim = 0.8))
  expect_identical(got$error, 'pipeline reached')
  expect_identical(got$opts, opts)
})

unlink(d, recursive = TRUE)
