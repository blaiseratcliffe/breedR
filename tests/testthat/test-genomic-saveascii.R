#### Context: genomic saveAscii reaches BLUPF90+ (#269) ####
context("genomic saveAscii (#269)")

## Under OPTION saveAscii preGSf90 writes GimA22i as text, one "i j value" row
## per element of the half matrix. BLUPF90+ reads GimA22i as binary unless its
## own parameter file has the same option. remlf90() gave saveAscii to preGSf90
## only, so BLUPF90+ 2.73 stopped with "Wrong file or format ... expected
## header:GIMA22I" and the fit failed with "The REML backend produced no
## solutions". gibbsf90() hands its genomic options, saveAscii included, to
## gibbsf90+ as well, which then reads the text file.
##
## The option name is preGSf90's and BLUPF90+'s, both built on Genomic Library
## 1.323: the preGSf90 readme (nce.ads.uga.edu/wiki/doku.php?id=readme.pregsf90)
## lists "OPTION saveAscii: Saves files intermediate matrices (GimA22i,G,Gi,etc)
## files as ASCII (default=binary)", and BLUPF90+ 2.73 lists the same option
## among its genomic options (blupf90+ --help-genomic, "Save and Read options").
## postGSf90 refuses it ("postGSf90 needs Ginverse in binary format / OPTION
## saveAscii not supported"), so remlf90() refuses it next to save_ginverse,
## whose only use is postgsf90().
##
## preGSf90 and the backends are mocked: what is checked is each parameter
## file as written to disk.

d <- tempfile('genomic_saveascii_')
dir.create(d)
snp <- file.path(d, 'geno.txt')
writeLines(c('1 0120', '3 1111'), snp)
ped <- data.frame(self = 1:4, sire = c(0, 0, 1, 1), dam = c(0, 0, 2, 2))
dat <- data.frame(self = 1:4, y = c(0.3, -1.2, 0.8, 1.5))

msg_of <- function(expr) tryCatch({expr; 'no error'}, error = conditionMessage)
options_of <- function(par) grep('^OPTION', par, value = TRUE)

## The parameter files written by a call, in order, read back from disk. The
## run stops once the n-th one is written: the last is the backend's own file.
parfiles <- function(call, n) {
  real_write <- write.progsf90
  got <- new.env()
  got$files <- list()
  got$dirs <- character(0)
  local_mocked_bindings(
    write.progsf90 = function(pf90, dir) {
      real_write(pf90, dir)
      got$files[[length(got$files) + 1L]] <- readLines(file.path(dir, 'parameters'))
      got$dirs <- union(got$dirs, dir)
      if (length(got$files) == n) stop('backend parameters written')
      invisible(NULL)
    },
    check_progsf90 = function(...) TRUE,
    check_genomic_programs = function(...) TRUE,
    run_pregsf90 = function(dir, bin_path) {
      writeLines('', file.path(dir, 'GimA22i'))
      'preGSf90 ran'
    }, .package = 'breedR')
  err <- msg_of(suppressWarnings(call))
  unlink(got$dirs, recursive = TRUE)
  list(error = err, files = got$files)
}

## remlf90() writes preGSf90's parameter file, then BLUPF90+'s
reml_files <- function(genomic)
  parfiles(remlf90(y ~ 1,
                   genetic = list(model = 'add_animal', pedigree = ped,
                                  id = 'self'),
                   genomic = genomic, data = dat), 2L)

test_that("remlf90() gives saveAscii to BLUPF90+ as well as to preGSf90 (#269)", {
  got <- reml_files(list(snp_file = snp, saveAscii = TRUE))
  expect_identical(got$error, 'backend parameters written')
  pregs <- options_of(got$files[[1]])
  blup  <- options_of(got$files[[2]])
  expect_identical(sum(pregs == 'OPTION saveAscii'), 1L)
  ## Before #269 BLUPF90+'s file had no saveAscii, and read the text GimA22i
  ## as binary.
  expect_identical(sum(blup == 'OPTION saveAscii'), 1L)
  expect_true('OPTION readGimA22i' %in% blup)
})

test_that("saveAscii = FALSE writes what leaving it out writes (#269)", {
  out <- reml_files(list(snp_file = snp))
  no  <- reml_files(list(snp_file = snp, saveAscii = FALSE))
  expect_identical(no$error, 'backend parameters written')
  expect_identical(no$files, out$files)
  expect_false(any(grepl('saveAscii', unlist(no$files))))
})

test_that("gibbsf90() gives saveAscii to gibbsf90+ once (#269)", {
  bin <- file.path(d, 'bin')
  dir.create(bin, showWarnings = FALSE)
  file.create(file.path(bin, grep('gibbsf90+', genomic_program_files(),
                                  value = TRUE, fixed = TRUE)))
  ## gibbsf90() writes its file, preGSf90's, then gibbsf90+'s again
  got <- parfiles(gibbsf90(y ~ 1,
                           genetic = list(model = 'add_animal', pedigree = ped,
                                          id = 'self'),
                           genomic = list(snp_file = snp, saveAscii = TRUE),
                           data = dat, breedR.bin = bin, n_samples = 10L), 3L)
  expect_identical(got$error, 'backend parameters written')
  expect_identical(sum(options_of(got$files[[3]]) == 'OPTION saveAscii'), 1L)
})

test_that("remlf90() refuses saveAscii next to save_ginverse before preGSf90 runs (#269)", {
  got <- reml_files(list(snp_file = snp, saveAscii = TRUE,
                         save_ginverse = TRUE))
  ## Before #269 the fit ran and failed in BLUPF90+; with the GimA22i read,
  ## postgsf90() would fail on the text G-inverse.
  expect_identical(got$error,
                   paste0("'genomic$saveAscii' cannot be combined with ",
                          "'save_ginverse': postGSf90 reads the G-inverse ",
                          "in binary only."))
  expect_length(got$files, 0L)
})

unlink(d, recursive = TRUE)
