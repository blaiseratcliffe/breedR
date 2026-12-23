### Fits from default starting variances with values far from the others that count as missing (#340, #349) ###
context("Fits from default starting variances with a large code for missing, or zeros (#340, #349)")

## 208 records of globulus, six of them missing; the reference is the same data with NA
d <- droplevels(subset(globulus, bl %in% levels(bl)[1:3]))
d$fam <- factor(d$mum)
with_six <- function(value, shift = 0) {
  d$phe_X <- d$phe_X + shift
  d$phe_X[c(3, 7, 11, 15, 20, 25)] <- value
  d
}
has_gibbs <- file.exists(file.path(breedR.getOption('breedR.bin'),
                                   if (breedR.os.type() == 'windows') 'gibbsf90+.exe' else 'gibbsf90+'))
renum <- function(data, options = NULL, traits = 'phe_X')
  renumf90_from_data(data, traits = traits, fixed = 'gg', random = 'bl', options = options)
## bl and residual, those of the first trait
variances <- function(m) {
  l <- m$output[grep('Genetic variance|Residual variance', m$output) + 1]
  as.numeric(sub('^ *([^ ]+).*', '\\1', l))
}

test_that("the fit of data prepared with a large code, or with zeros, is that of the data with NA (#349)", {
  skip_if_not(check_renumf90(quiet = TRUE) && check_progsf90(quiet = TRUE))
  rounds <- function(m) sum(grepl('In round', m$output))
  same_as_na <- function(value, options, shift) {
    ref <- remlf90_from_renum(renum(with_six(NA, shift)))
    m <- remlf90_from_renum(renum(with_six(value, shift), options))
    expect_true(all(variances(ref) > 0))
    expect_equal(variances(m), variances(ref))
    expect_equal(m$solutions, ref$solutions, tolerance = 1e-8)
    expect_identical(rounds(m), rounds(ref))
  }
  same_as_na(-9999, 'missing -9999', 0)
  ## 0 is the code without the option, and far from a trait with a mean of about 10000
  same_as_na(0, NULL, 10000)
})

test_that("a 0/1 trait has a start from which its fit and that of a trait beside it can end (#349)", {
  skip_if_not(check_renumf90(quiet = TRUE) && check_progsf90(quiet = TRUE))
  d$bin <- as.numeric(d$phe_X > stats::median(d$phe_X))
  ## the zeros are observations if the option comes with the fit
  m <- remlf90_from_renum(renum(d, traits = 'bin'), progsf90.options = 'missing -99')
  expect_equal(variances(m), c(0.029843, 0.22176), tolerance = 1e-3)
  expect_equal(variances(m), unname(remlf90(bin ~ gg, random = ~ bl, data = d)$var[, 1]), tolerance = 1e-3)
  ## without it they are missing, which leaves nothing to estimate for bin
  m <- remlf90_from_renum(renum(d, traits = c('phe_X', 'bin')))
  expect_equal(variances(m), c(1.354, 10.03), tolerance = 1e-3)
  expect_equal(variances(m), variances(remlf90_from_renum(renum(d))), tolerance = 1e-3)
})

test_that("the chain of gibbsf90() with a large code is that of the data with NA (#340)", {
  skip_if_not(has_gibbs)
  run <- function(value, opt = NULL, ...)
    suppressMessages(gibbsf90(phe_X ~ gg, random = ~ fam, data = with_six(value), n_samples = 500, thin = 5,
                              seed = c(11, 22), progsf90.options = opt, ...))
  ## with a prior the initial variances are its scale, so the chain keeps their mark
  for (prior in list(NULL, c(2, 5, -1, 5))) {
    ref <- run(NA, prior = prior)
    g <- run(-9999, 'missing -9999', prior = prior)
    expect_identical(dim(ref$samples), c(100L, 2L))
    expect_equal(g$samples, ref$samples)
    expect_equal(g$solutions, ref$solutions)
  }
})

test_that("gibbsf90_from_renum() starts where the data with NA do (#349)", {
  skip_if_not(check_renumf90(quiet = TRUE) && has_gibbs)
  run <- function(rn) suppressWarnings(gibbsf90_from_renum(rn, n_samples = 200, thin = 1, seed = c(11, 22)))
  expect_equal(run(renum(with_six(-9999), 'missing -9999'))$solutions, run(renum(with_six(NA)))$solutions)
})
