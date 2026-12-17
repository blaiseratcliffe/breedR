### Integration test: genomic saveAscii in remlf90() (#269) (requires binaries) ###

context("ssGBLUP with genomic saveAscii (#269)")

## With saveAscii preGSf90 writes GimA22i as text and BLUPF90+ must be told to
## read it so; before #269 it was not, and the fit failed with "The REML backend
## produced no solutions". The text matrix is the binary one printed to 12
## decimals, so the fit must match the one without saveAscii, which reads the
## binary GimA22i.

set.seed(7)
sa_dat <- globulus[1:300, ]
sa_ids <- sa_dat$self[1:60]
sa_G <- matrix(sample(0:2, 60 * 200, replace = TRUE,
                      prob = c(0.25, 0.5, 0.25)), 60)
sa_dir <- tempfile('saveascii_')
dir.create(sa_dir)
sa_snp <- file.path(sa_dir, 'snp.txt')
write_snp_file(sa_G, ids = sa_ids, file = sa_snp)

sa_fit <- function(...)
  suppressMessages(
    remlf90(phe_X ~ 1,
            genetic = list(model = 'add_animal',
                           pedigree = globulus[, 1:3], id = 'self'),
            genomic = list(snp_file = sa_snp, verify_parentage = 0L, ...),
            data = sa_dat))

test_that("a fit with saveAscii = TRUE matches the fit without it (#269)", {
  ref <- sa_fit()
  asc <- sa_fit(saveAscii = TRUE)

  ## BLUPF90+ read the text GimA22i: "1 1 <value>" on its first row, where the
  ## binary file starts with a record holding the header GIMA22I
  expect_match(readLines(file.path(asc$reml$dir, 'GimA22i'), n = 1L),
               '^1 1 ')
  expect_true('OPTION saveAscii' %in%
                readLines(file.path(asc$reml$dir, 'parameters')))

  expect_equal(as.numeric(logLik(asc)), as.numeric(logLik(ref)),
               tolerance = 1e-8)
  expect_equal(asc$var, ref$var, tolerance = 1e-6)
  expect_equal(fixef(asc), fixef(ref), tolerance = 1e-6)
  expect_equal(ranef(asc), ranef(ref), tolerance = 1e-6)
  expect_equal(asc$genomic$freq, ref$genomic$freq)
})

unlink(sa_dir, recursive = TRUE)
